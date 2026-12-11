# run in rapid-scanpy env 
import numpy as np
import pandas as pd
import glob
import scipy 
from tqdm import tqdm 
import anndata
import h5py
import scanpy as sc 
import os
import sklearn
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor, as_completed
import gc 
import time 
from functools import partial
import pyarrow.parquet as pq
from sklearn.cluster import DBSCAN
from scipy.stats import multivariate_normal as mvn
import scipy.sparse as sp
from scipy.spatial import cKDTree

# Get the list of donors 
ROOT_DATA_PATH = r'/mnt/xuisebnas2/Lab/Bereket_SEA_AD__SoniaHuntingtonAnalysis/Sonia_Huntington_MERFISH_dataset'
SAVE_ROOT_PATH = r'/mnt/xuisebnas2/Lab/Bereket_SEA_AD__SoniaHuntingtonAnalysis/analysis_result/SoniaMERFISH_outs'
H5AD_PATH = r'/mnt/xuisebnas2/Lab/Bereket_SEA_AD__SoniaHuntingtonAnalysis/analysis_result/SoniaMERFISH_outs/SM_matched_adata_AGG_CGG.h5ad'





def em_cytoplasm(X, g, lab, G, k=100, r_step=1.5, lam=0.5, max_iter=30, max_grow = 10, r_bg = None, k0 = 30, tag = ''):
    """X (n,3) µm, g (n,) int gene codes, lab (n,) cell index 0..C-1 or -1 = unassigned., max_grow the distance for max expansion
    r_bg (µm): distance from the ORIGINAL cell at which background wins when expression is tied (default max_grow/2)
    k0: number of nearest original transcripts searched to find the distance to the candidate's own cell"""
    if r_bg is None:
        r_bg = max_grow / 2
    n = len(X)
    _, nb = cKDTree(X).query(X, k=k)                         # fixed neighbourhoods (includes self)
    H = sp.csr_matrix((np.ones(n * k, np.float32), # 1D vector which is concat of all  k neighbor for each transcript, each neighor is 1 count
                       (np.repeat(np.arange(n), k), g[nb].ravel())), # these are row and col index 
                         shape=(n, G)
                         )
    H.sum_duplicates() # sum entires that share the same (row,col)
    H.data = np.sqrt(H.data / k)         # Hellinger: unit-norm rows
    lab = lab.copy()
    lab0 = lab.copy()                                # original (segmentation) labels, never updated
    i0 = np.flatnonzero(lab0 >= 0)
    tree0 = cKDTree(X[i0])                           # tree of ORIGINAL cell transcripts
    d0, _ = tree0.query(X, distance_upper_bound=max_grow)
    can_join = np.isfinite(d0)                      # within max_grow of the ORIGINAL cells
    cost_bg_dist = lam * r_bg / max_grow             # background physical cost (constant)
    for it in range(max_iter):
        A = lab >= 0; iA = np.flatnonzero(A); U = np.flatnonzero(~A)
        C = lab.max() + 1 # number of cells within the window
        P = np.bincount(lab[A] * G + g[A], minlength=C * G).reshape(C, G).astype(np.float32) # count per cell
        P = np.sqrt(P / P.sum(1, keepdims=True).clip(1))     # cell profiles
        pb = np.bincount(g[U], minlength=G).astype(np.float32)
        pb = np.sqrt(pb / pb.sum())                          # background profile
        d, j = cKDTree(X[iA]).query(X[U], distance_upper_bound=r_step)
        ok = np.isfinite(d) & can_join[U]
        u, c, d = U[ok], lab[iA[j[ok]]], d[ok]               # candidates + their nearest cell
        Hu = H[u] # neighborhood expression profile for unassigned transcripts 
        rows = np.repeat(np.arange(len(u)), np.diff(Hu.indptr)) # Hu.indptr gives us the start and end index of values corresponging 
                                                                # to each row in data. e.g data[indptr[i]:indptr[i+1]] correspond to non-zero values in row i
        dot_c = np.bincount(rows, Hu.data * P[c[rows], Hu.indices], minlength=len(u))
        dot_b = Hu @ pb
        # distance from each candidate to the ORIGINAL transcripts of its own cell c
        # (accumulates as the cell grows, unlike the per-step d)
        if False:
            dk, jk = tree0.query(X[u], k=k0, distance_upper_bound=max_grow)   # sorted ascending
            valid = np.isfinite(dk)
            lk = np.full(dk.shape, -1, dtype=lab0.dtype)
            lk[valid] = lab0[i0[jk[valid]]]                      # original label of each neighbour
            match = lk == c[:, None]
            dc = np.where(match.any(1),
                        dk[np.arange(len(u)), match.argmax(1)],  # nearest neighbour belonging to c
                        max_grow)                              # c not among k0 nearest -> max penalty
            cost_c = (2 - 2 * dot_c) + lam * dc / max_grow       # expression + distance from original cell
            cost_b = (2 - 2 * dot_b) + cost_bg_dist              # background: constant physical cost
        
        cost_c = (2- 2*dot_c) * (1 + lam * d / r_step)
        cost_b = (2 - 2*dot_b) * (1 + cost_bg_dist)
        new = cost_c < cost_b
        # testing save dot_c and dot_b to quickly check the distribution 
        if False:
            np.save(rf'/mnt/xuisebnas2/Lab/Bereket_SEA_AD__SoniaHuntingtonAnalysis/analysis_result/SoniaMERFISH_outs/debugging/dot_b_{it}_{tag}.npy',dot_b, allow_pickle = True)
            np.save(rf'/mnt/xuisebnas2/Lab/Bereket_SEA_AD__SoniaHuntingtonAnalysis/analysis_result/SoniaMERFISH_outs/debugging/dot_c_{it}_{tag}.npy',dot_c, allow_pickle = True)
        if not new.any():
            break                                            # equilibrium: no new assignments
        lab[u[new]] = c[new]
    return lab

def run_task(task):
    """
    Perform the cell soma clustering 

    """
    # 1. load in the single-molecule files
    fl = ROOT_DATA_PATH + os.sep + 'Sonia_Huntington_MERFISH_SM' + os.sep + task['sm_file']
    # make sure the file exists 
    if not os.path.exists(fl):
        print(f'Detected transcript for sample:{task["patient"]}  missing')
        return 
    ds = pq.read_table(fl, columns=['global_x','global_y','global_z','gene','cell_id','in_nuc'],
                        read_dictionary=['gene','cell_id']).to_pandas() # read gene and cell_id as categorical to save memmory
     
    ds = ds.astype({'global_x':'float32','global_y':'float32','global_z':'float32','in_nuc':'int8'})
    
    # vectorized spliting of string using .str method, each method returns a series so it has to be followed 
    # with another str to apply another method
    # +++ get unique cell-id 
    codes, uniques = pd.factorize(ds['cell_id']) # encode object as enumerated type (numerical representation) or categorical variable  
    fov_u = pd.Series(uniques).str.split('-', n=1).str[0].str.rsplit('_',n=1).str[0].to_numpy() # n=1 splits only the first one,
                                                                                                # and rsplit does it in reverse order
    ds['fov'] = fov_u[codes]

    # derive the FOV label for the background signal, 
    # get the centriod of the FOV, based on labeled transcripts 
    is_bg = (ds['cell_id'] == 'UNASSIGNED').to_numpy() # compute the mask once
    fov_cm = (ds.loc[~is_bg,['fov','global_x','global_y']]
                .groupby('fov', sort=False,observed=True) # sorted=False,observed=True keeps it as it is
                .median())
    # TODO: need to change this to have rectangular FOV. with CKTree, the FOV borders are not accurate.
    _,ii = scipy.spatial.cKDTree(fov_cm.to_numpy()).query(
                 ds.loc[is_bg,['global_x','global_y']].to_numpy(),k=1,workers=-1)
    fov = ds['fov'].to_numpy(copy=True) 
    fov[is_bg] = fov_cm.index.to_numpy()[ii]
    ds['fov'] = pd.Categorical(fov)
    # clean up space
    del codes, uniques, fov_u, fov, is_bg, ii; gc.collect()
    
    # identify the fov groups 
    fov_rows = ds.groupby('fov', sort = False, observed = True).indices # read row postions instead of all dataframe
    cell_fovs = ds[ds['cell_id'] != 'UNASSIGNED'].groupby('cell_id', observed=True)['fov'].unique().to_dict()

    # ++++ integer codes: fast per-cell lookups instead of string comparisons 
    gene_cat = ds['gene'].cat.categories
    gcode = ds['gene'].cat.codes.to_numpy()            # int16, one per transcript 
    cell_cat  = ds['cell_id'].cat.categories
    ccode     = ds['cell_id'].cat.codes.to_numpy()     # int32, one per transcript
    BG        = cell_cat.get_loc('UNASSIGNED')
    G         = len(gene_cat)
    z, x, y   = (ds[c].to_numpy() for c in ['global_z', 'global_x', 'global_y'])   # views, no copy

    # For each cell type compute the transcript based somatic clustering  (based on iterative EM algorithm)
    ds_result = []
    for icellSEL,e1,cortical_layer,CAG_ in tqdm(zip(task['icells'],task['celltype'],task['cortical_layer'], task['CAG_mut']), total = len(task['icells'])):
        try:
            # get the detected transcripts within the fov associated with the cell
            fovs = cell_fovs.get(icellSEL)
            if fovs is None:
                print(f'No transcript -- {e1}:{icellSEL}')
                continue
            # add the nearest neighboring FOVS
            fovs = fovs.to_numpy()
            lo_f,hi_f = fov_cm.loc[fovs].min(0).values,fov_cm.loc[fovs].max(0).values
            keep_fov = ((fov_cm.values > lo_f - 400) & (fov_cm.values < hi_f + 400)).all(axis=-1)
            fovs = fov_cm.index[keep_fov]

            if False:
                # once per file, after reading ds
                T = 50.0                                               # tile size, µm
                tx = (x // T).astype(np.int64); ty = (y // T).astype(np.int64)
                tile = tx * 1_000_000 + ty
                order = np.argsort(tile, kind='stable'); tile_s = tile[order]; del tile, tx, ty
                # bounding boxes of the sampled cells only
                tcode = cell_cat.get_indexer(task['icells'])
                sel = np.flatnonzero(np.isin(ccode, tcode))
                cell_rows = pd.Series(sel).groupby(ccode[sel]).indices    # code -> positions within sel

                # per cell
                c0 = cell_cat.get_loc(icellSEL)
                cr = sel[cell_rows[c0]]
                lo = np.array([z[cr].min(), x[cr].min(), y[cr].min()]) - 25
                hi = np.array([z[cr].max(), x[cr].max(), y[cr].max()]) + 25
                keys = [i * 1_000_000 + j for i in range(int(lo[1] // T), int(hi[1] // T) + 1)
                                        for j in range(int(lo[2] // T), int(hi[2] // T) + 1)]
                rows = np.concatenate([order[np.searchsorted(tile_s, k):np.searchsorted(tile_s, k, side='right')] for k in keys])
           
            rows = np.concatenate([fov_rows[f] for f in fovs.to_numpy()]) # row positions of this cell's FOVs
            icell = ccode[rows]
            genes = gcode[rows]
            is_cell = icell == cell_cat.get_loc(icellSEL)
            is_bg = icell == BG
            # set the background to -1 
            icell[is_bg] = -1
            Xall = np.column_stack([z[rows], x[rows], y[rows]])
            # restrict to certain window around the cell. Large enough to include the process of the cell
            lo,hi = Xall[is_cell].min(0) - 25,Xall[is_cell].max(0) + 25 # 50 um windown
            keep = ((Xall >= lo) & (Xall <= hi)).all(axis=1)
            Xall = Xall[keep]
            genes = genes[keep]
            icell = icell[keep]

            # icells is codes index based on the unique cell-id on the full section. 
            # Restrict it to only reflect the unique index within the local window 
            A = icell >= 0 
            u_codes,icell[A] = np.unique(icell[A], return_inverse = True)
            tgt = np.searchsorted(u_codes, cell_cat.get_loc(icellSEL))      # target's local label, 
                                                                            # the new index for the cellID based
                                                                            # the order of the cells within the FOV
            lab_em = em_cytoplasm(X = Xall,g = genes, lab = icell, G = G, max_iter=50, tag = e1, lam=0.5,max_grow = 20)
            keep_tgt = lab_em == tgt
            r = rows[keep][keep_tgt]
            X_df = pd.DataFrame({
                    'global_x': x[r], 'global_y': y[r], 'global_z': z[r],
                    'gene': ds['gene'].values[r], 'in_nuc': ds['in_nuc'].values[r],
                    'em_added': icell[keep_tgt] < 0,# True = was UNASSIGNED, gained by EM 
                     })        
            
            ds_result.append(X_df.assign(em_cell=icellSEL, supertype=e1,cortical_layer = cortical_layer ,CAG_mut = CAG_, patient = task['patient']))

        except Exception as e:
            print(f'FAILED {task["patient"]} {e1}:{icellSEL} -> {e!r}', flush=True)  
            continue 

    # save the result into a paraquet file 
    if not ds_result:
        print(f'No results for {task["patient"]}/{task["sm_file"]}', flush=True)
        return
    # out = f'{SAVE_ROOT_PATH}/density_based_clustering_fulldataset_celltype/{task["patient"]}_{os.path.splitext(task["sm_file"])[0]}.parquet'
    out = out_path(task)
    os.makedirs(os.path.dirname(out),exist_ok=True)
    res = pd.concat(ds_result, ignore_index = True)
    res[['supertype', 'cortical_layer', 'patient']] = res[['supertype', 'cortical_layer', 'patient']].astype('category')
    res.to_parquet(out, index = False)
    print(f'saved {out}: {res["em_cell"].nunique()} cells, {len(res)} rows', flush=True)

   
def prepare_tasks():
    # ++ Load the adata object 
    adata = anndata.read_h5ad(H5AD_PATH) # This contains the annotation of layers + sm-parquet file    
    print('Identified enriched genes...')
    print('sampling cells...')
    # +++ compute the estimate of the CAG length based on the calibration values in Sonia et.al 2026 Cell
    # +++ 1. Estimated Mean CAG
    # Change the CAG probe brightness to CAG length estimate
    adata.obs['CAG_length'] = [
        (cag_level - 0.0464) / 0.0024 if batch == 'Aug' else (cag_level - 0.0462) / 0.003
        for cag_level, batch in zip(adata.obs['CAG'], adata.obs['batch'])
    ]

    #NOTE: wildtype allele for each sample/donor was estimated through cDNA isolated from an adjacent tissue section by capillary electrophoresis (outsourced to Laragen/TransnetYX).
    wt_allele = {
        "C1": 30, "C3": 19, "C4": 19, "C5": 17,
        "H1": 22, "H2": 20, "H3": 19, "H4": 20, "H5": 19
    }

    # estimate the length of mutant CAG. That is  by how much the CAG has been repeated. 
    for pt in adata.obs['patient'].unique():
        if pt in wt_allele:
            mask = adata.obs['patient'] == pt
            adata.obs.loc[mask, "CAG_mut"] = (
                adata.obs.loc[mask, "CAG_length"] * 2 - wt_allele[pt]
            )
    # estimate of the value of expansion. 
    adata.obs['Expansion'] = adata.obs['CAG_mut'] >= 150
    adata.obs['Expansion'] = adata.obs['Expansion'].apply(lambda x: True if x else False)

    if False:
        # keep only cells with CAG value 
        keep = (adata.obs['cluster_names'] != '') & (~adata.obs['CAG'].isna())
        obs = adata.obs[keep].copy()
        # Bin/digitize the CAG_length 
        # bin_sz = 30
        # obs['CAG_bins'] = bin_sz*(obs['CAG_mut'].values//bin_sz) # bin the CAG length into segment of length 10
        obs['CAG_bins'] = pd.cut(obs['CAG_mut'],[-np.inf,40,80,150,300,np.inf], # manually set the bin edges
                                labels=['<40','40-80','80-150','150-300','>=300'] )

        # +++ sample cells 
        sampled = (obs.sample(frac=1, random_state=7) # frac=1 means "sample 100% of the rows", so this just shuffles all rows into a random order
                .groupby(['patient','cluster_names','CAG_bins'], observed = True) # groups the shuffled cells by  patient x cell type x CAG bins. Each group is one combination, observed = True keeps only combination that actually contain cells
                .head(5)) # This keeps the first 100 rows of each group, a group with fewer than 100 cells keeps all its cells.
                # NOTE: sampled is a *single DataFrame, not a list of groups. it is concatenation of sampled rows of  obs
                #  it index holds the sampled cell IDs, it still has cluster_names, spatial modules_annot and parquet_fl
    # test on manually selected cells.
    manual_selected_cells = ['Conv_zscan__089_8900049-3-3-1-1',
    'Conv_zscan__089_8900102-3-3-1-1',
    'Conv_zscan__093_9300061-3-3-1-1',
    'Conv_zscan__089_8900048-3-3-1-1']
    sampled = adata.obs.loc[manual_selected_cells].copy()
    # get transcripts corresponding to the parquert fle and the 
    # +++ generate one task per parquet file from it
    tasks = []
    for fl, df in sampled.groupby('parquet_fl', observed=True):
        tasks.append({
            'sm_file':fl,
            'icells':df.index.to_numpy(),
            'celltype':df['cluster_names'].to_numpy(), # NOTE: this is one label per cell
                                                       # NOTE: this is important because each task mixes cell type 
                                                       # as they are grouped by parquet file
            'cortical_layer': df['spatial_module_annot'].to_numpy(),
            'patient':df['patient'].to_numpy()[0],# since they are the same kept just one string
            'CAG_mut':df['CAG_mut'].to_numpy(),
        })
    return tasks

def out_path(task):
    return f'{SAVE_ROOT_PATH}/density_based_clustering_fulldataset_celltype_EM/{task["patient"]}_{os.path.splitext(task["sm_file"])[0]}.parquet'

if __name__ == '__main__':
    import pdb
    pdb.set_trace()
    tasks = prepare_tasks()
    tasks = [t for t in tasks if not os.path.exists(out_path(t))] # excluded tasks already completed. 
    sm_dir = ROOT_DATA_PATH + os.sep + 'Sonia_Huntington_MERFISH_SM' + os.sep 
    tasks.sort(key=lambda t: os.path.getsize(sm_dir + t['sm_file']), reverse=True) # sort so that biggest file get processed first
    run_task(tasks[-1])
    if False:
        print('Running tasks...')
        with ProcessPoolExecutor(max_workers=2, max_tasks_per_child=1) as ex:
            futs = {ex.submit(process_sections, t, ibest_genes): t['sm_file'] for t in tasks}
            for f in as_completed(futs):
                try: f.result()
                except Exception as e: print(f'TASK FAILED {futs[f]}: {e!r}', flush=True)    
    print('DONE!')