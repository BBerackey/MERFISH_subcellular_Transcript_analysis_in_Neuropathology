# parallized across the full dataset. 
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

# Get the list of donors 
ROOT_DATA_PATH = r'/mnt/xuisebnas2/Lab/Bereket_SEA_AD__SoniaHuntingtonAnalysis/Sonia_Huntington_MERFISH_dataset'
SAVE_ROOT_PATH = r'/mnt/xuisebnas2/Lab/Bereket_SEA_AD__SoniaHuntingtonAnalysis/analysis_result/SoniaMERFISH_outs'
H5AD_PATH = r'/mnt/xuisebnas2/Lab/Bereket_SEA_AD__SoniaHuntingtonAnalysis/analysis_result/SoniaMERFISH_outs/SM_matched_adata_AGG_CGG.h5ad'



def em_refine(Xw, gw, init_soma, theta_bg, theta_prior, n_iter=30, r_min=3, r_max=15, alpha=50, tol=1e-4):
    """Xw: (n,3) positions in window, gw: (n,) gene codes, init_soma: bool mask from DBSCAN."""
    G = len(theta_bg)
    vol = np.prod(Xw.max(0) - Xw.min(0))                     # uniform background density
    mu, cov = Xw[init_soma].mean(0), np.cov(Xw[init_soma].T)
    theta = (np.bincount(gw[init_soma], minlength=G) + alpha * theta_prior); theta /= theta.sum()
    pi_s, ll_old = init_soma.mean(), -np.inf
    for _ in range(n_iter):
        # E-step
        ls = np.log(pi_s) + mvn.logpdf(Xw, mu, cov) + np.log(theta[gw] + 1e-12)
        lb = np.log(1 - pi_s) - np.log(vol) + np.log(theta_bg[gw] + 1e-12)
        m = np.maximum(ls, lb); r = np.exp(ls - m) / (np.exp(ls - m) + np.exp(lb - m))
        ll = (m + np.log(np.exp(ls - m) + np.exp(lb - m))).sum()
        # M-step
        w = r / r.sum()
        mu = w @ Xw
        d = Xw - mu; cov = (d * w[:, None]).T @ d
        ev, V = np.linalg.eigh(cov); cov = V @ np.diag(np.clip(ev, r_min**2, r_max**2)) @ V.T   # keep soma size plausible
        theta = np.bincount(gw, weights=r, minlength=G) + alpha * theta_prior; theta /= theta.sum()
        pi_s = r.mean()
        if ll - ll_old < tol * abs(ll): break
        ll_old = ll
    return r, mu, cov

def process_sections(task,ibest_genes_dict):
    """
    Perform the cell soma clustering 
    """
    print(f'Started running {task["patient"]}...')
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
    best_mask = {ct: gene_cat.isin(g) for ct, g in ibest_genes_dict.items()}       # cell type -> boolean mask over genes
    # gcode and ccode are the integer codes pans already stroe for categorical columns, so they cost no extra memory

    # for each cell type compute the transcript based somatic clustering 
    
    ds_result = [] # full dataframe, subset of detected transcript 
    for icellSEL,e1,cortical_layer,CAG_ in tqdm(zip(task['icells'],task['celltype'],task['cortical_layer'], task['CAG_mut']), total = len(task['icells'])):
        try:
            # get the detected transcripts within the fov associated with the cell 
            fovs = cell_fovs.get(icellSEL)
            if fovs is None:
                print(f'No transcript -- {e1}:{icellSEL}')
                continue
            rows = np.concatenate([fov_rows[f] for f in fovs.to_numpy()]) # row positions of this cell's FOVs
            icell = ccode[rows]
            genes = gcode[rows]
            is_cell = icell == cell_cat.get_loc(icellSEL)
            is_bg = icell == BG
            # gene counts in the cell vs in the background: bincount on codes, equivalent to np.unique(, return_counts=True) on string gene
            cnt_c = np.bincount(genes[is_cell], minlength=G)
            cnt_b = np.bincount(genes[is_bg], minlength=G)
            enrich = (cnt_c / cnt_c.sum())/(cnt_b / cnt_b.sum() + 1e-11)
            gene_ok = (cnt_c > 0) & (enrich > 3) & best_mask[e1] # >3-fold enriched AND a marker of this cell type
            kp = gene_ok[genes] # NOTE: what this is doing is converting the mask for unique genes into the mask for each transcript
                                # basically replacing np.isin()
            Xall = np.column_stack([z[rows], x[rows], y[rows]]) # all spots in the FOV
            keep = kp & (is_bg | is_cell) # use only the transcripts that are either in the background or assigned to the cell
            Xall_kp = Xall[keep]
            X_cell_kp = Xall[kp & is_cell]
            X_bk = Xall[kp & is_bg]

            N = 5
            if (len(X_cell_kp) <= N) | (len(X_bk) <= N):
                print(f'Too few transcripts ({len(X_cell_kp)}) - {e1}:{icellSEL}', flush=True)
                continue
            dd,_ = scipy.spatial.KDTree(X_cell_kp).query(X_cell_kp,N)
            dth = np.median(dd[:,-1])
            dd,_ = scipy.spatial.KDTree(X_bk).query(X_bk,N)
            dth_bk = np.median(dd[:,-1])

            # DBSCAN clustering 
            beta = .5
            lab = DBSCAN(eps= dth + beta*(dth_bk - dth), min_samples=N).fit(Xall_kp).labels_
            dd, ii = scipy.spatial.KDTree(Xall_kp).query(X_cell_kp)
            bd,cts = np.unique(lab[ii], return_counts = True)
            bd,cts = bd[bd != -1],cts[bd != -1] # remove the background/noise clustering
            if len(bd) == 0:
                continue
            best = bd[np.argmax(cts)]
            X = Xall_kp[best == lab] # soma transcript cluster 

            # Get all transcripts within 2 um of the soma: query only points inside teh soma's bounding box + 2um,
            # Exact: any point closer than 2 um is inside this box.
            lo,hi = X.min(0) - 2, X.max(0) + 2
            near = np.flatnonzero(np.all((Xall >= lo) & (Xall <= hi), axis=1))
            dd,_ = scipy.spatial.KDTree(X).query(Xall[near], distance_upper_bound = 2)

            # Build data-frames
            Xall_kp_df = ds.iloc[rows[keep][best == lab]]
            Xall_df = ds.iloc[rows[near[dd < 2]]]
            ds_result.append(Xall_kp_df.assign(cell=icellSEL, supertype=e1,cortical_layer = cortical_layer ,CAG_mut = CAG_, patient = task['patient'] ,set='somatic_ds'))
            ds_result.append(Xall_df.assign(cell=icellSEL, supertype=e1, cortical_layer = cortical_layer ,CAG_mut = CAG_, patient = task['patient'],set='all_ds'))
                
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
    res[['supertype', 'cortical_layer', 'patient','set']] = res[['supertype', 'cortical_layer', 'patient', 'set']].astype('category')
    res.to_parquet(out, index = False)
    print(f'saved {out}: {res["cell"].nunique()} cells, {len(res)} rows', flush=True)

    
        

def prepare_tasks_SoniaMERFISH():
    
    # ++ Load the adata object 
    adata = anndata.read_h5ad(H5AD_PATH) # This contains the annotation of layers + sm-parquet file
    # Normalize the count matrix. 
    adata.X = adata.obsm['X_raw'].copy()
    # Normalize the expression matrix -- log1p normalization 
    total_count = adata.X.sum(axis=-1)
    sc.pp.normalize_total(adata, target_sum = np.median(total_count))
    sc.pp.log1p(adata)
    # cell type 
    celltype_list = list(set(adata.obs['cluster_names']))
    all_genes = np.asarray(adata.var_names)

    # For each cell-type prepare genes that are differentially enriched ++ per sample per cell type
    ibest_genes = {}
    Xs = np.asarray(adata.X)
    mean_all = Xs.mean(0) # baseline expression
    for e1 in celltype_list:
        keep_cells = adata.obs['cluster_names'] == e1
        # lfc =  Xs[(keep_cells).values].mean(0) - Xs[(~keep_cells).values].mean(0) # compare with other cell types
        # ibest_genes[e1] = all_genes[lfc > 0.5]
        # if no selected genes, pick top 100 genes with postive lfc
        # if not len(ibest_genes[e1]):
        #     ibest_genes[e1] = all_genes[(lfc > 0) & (lfc >= np.sort(lfc)[-100])]
        lfc =  Xs[(keep_cells).values].mean(0) - mean_all
        ibest_genes[e1] = all_genes[lfc > 0] # keeping all gene expressed above baseline.
        
    print('Identified enriched genes...')
    print('sampling cells...')
    # +++ sample cells per section per cell type per donor 
    # deprecated 
    # +++ 1. onehot array for layers 
    # unq_modules = np.unique(adata.obs['spatial_module_annot'])
    # onehot_layers = np.asarray(adata.obs['spatial_module_annot'])[:,np.newaxis] == unq_modules[np.newaxis,:]
    # # +++ onehot array for patient/samples 
    # unq_samples = np.unique(adata.obs['patient'])
    # onehot_samples = np.asarray(adata.obs['patient'])[:,np.newaxis] == unq_samples[np.newaxis,:]
    # # +++ onehot array for celltypes 
    # unq_celltype = np.unique(adata.obs['cluster_names'])
    # unq_celltype = unq_celltype[unq_celltype != '']
    # onehot_celltype = np.asarray(adata.obs['cluster_names'])[:,np.newaxis] == unq_celltype[np.newaxis,:]
    # get all combination of index for layer, sample and celltype
    # index_comp = [(celltype_idx,sample_idx,layer_idx) for celltype_idx in np.arange(len(unq_celltype)) for sample_idx in np.arange(len(unq_samples)) for layer_idx in np.arange(len(unq_modules))]
    # +++ 2. loop through the combination of cell index 
    # rng =np.random.default_rng(7)
    # tasks = []
    # for index_ in tqdm(index_comp, desc = 'sampling cells'):
    #     i,j,k = index_
    #     # skip if it is blank/unassigned cell type
    #     keep = np.column_stack([onehot_celltype[:,i], onehot_samples[:,j], onehot_layers[:,k]]).all(axis = -1)
    #     if not keep.any():
    #         continue
    #     sampled_index = rng.choice(np.where(keep)[0], size = np.minimum(100, keep.sum()), replace = False)
    #     tasks += [
    #                 {
    #                 'icells': adata.obs_names[sampled_index].to_numpy(),
    #                 'igenes': ibest_genes[(unq_celltype[i])],
    #                 'celltype': unq_celltype[i],
    #                 'sample':unq_samples[j],
    #                 'cortical_layer':unq_modules[k],
    #                 'sm_file':adata.obs.iloc[sampled_index]['parquet_fl'].unique().tolist()
    #                 }
    #             ]
    # +++++++++++++++++++++++++++++++++++ 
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
        # sample only from cortex and HD samples with CAG repeate quantification
        # samples cell that are HD  with CAG measurement or that are in  control samples 
        # keep = (adata.obs['cluster_names'] != '') & (((~adata.obs['CAG'].isna()) & (adata.obs['HD'])) | ~adata.obs['HD'])

        sampled = (obs.sample(frac=1, random_state=7) # frac=1 means "sample 100% of the rows", so this just shuffles all rows into a random order
                .groupby(['patient','cluster_names','CAG_bins'], observed = True) # groups the shuffled cells by  patient x cell type x CAG bins. Each group is one combination, observed = True keeps only combination that actually contain cells
                .head(20)) # This keeps the first 100 rows of each group, a group with fewer than 100 cells keeps all its cells.
                # NOTE: sampled is a *single DataFrame, not a list of groups. it is concatenation of sampled rows of  obs
                #  it index holds the sampled cell IDs, it still has cluster_names, spatial modules_annot and parquet_fl
    # test on manually selected cells.
    manual_selected_cells = ['Conv_zscan__037_3700113-3-3-1-1',
 'Conv_zscan__037_3700037-3-3-1-1',
 'Conv_zscan__037_3700029-3-3-1-1',
 'Conv_zscan__037_3700038-3-3-1-1',
 'Conv_zscan__035_3500013-3-3-1-1',
 'Conv_zscan__037_3700112-3-3-1-1',
 'Conv_zscan__089_8900049-3-3-1-1',
 'Conv_zscan__089_8900102-3-3-1-1',
 'Conv_zscan__035_3500096-3-3-1-1',
 'Conv_zscan__035_3500112-3-3-1-1',
 'Conv_zscan__093_9300061-3-3-1-1',
 'Conv_zscan__089_8900048-3-3-1-1']
    sampled = adata.obs.loc[manual_selected_cells].copy()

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
            'CAG_mut':df['CAG_mut'].to_numpy()
        })
    
    return tasks, ibest_genes

def out_path(task):
    return f'{SAVE_ROOT_PATH}/density_based_clustering_fulldataset_celltype_testing/{task["patient"]}_{os.path.splitext(task["sm_file"])[0]}.parquet'

if __name__ == '__main__':
    import pdb
    pdb.set_trace()
    tasks,ibest_genes = prepare_tasks_SoniaMERFISH()
    tasks = [t for t in tasks if not os.path.exists(out_path(t))] # excluded tasks already completed. 
    sm_dir = ROOT_DATA_PATH + os.sep + 'Sonia_Huntington_MERFISH_SM' + os.sep 
    tasks.sort(key=lambda t: os.path.getsize(sm_dir + t['sm_file']), reverse=True) # sort so that biggest file get processed first
    process_sections(tasks[-1], ibest_genes)
    if False:
        print('Running tasks...')
        with ProcessPoolExecutor(max_workers=2, max_tasks_per_child=1) as ex:
            futs = {ex.submit(process_sections, t, ibest_genes): t['sm_file'] for t in tasks}
            for f in as_completed(futs):
                try: f.result()
                except Exception as e: print(f'TASK FAILED {futs[f]}: {e!r}', flush=True)    
    print('DONE!')


