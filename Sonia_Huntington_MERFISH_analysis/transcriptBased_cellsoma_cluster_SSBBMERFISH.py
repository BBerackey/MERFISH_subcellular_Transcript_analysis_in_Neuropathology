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

# Get the list of donors 
ROOT_DATA_PATH = r'/mnt/xuisebnas2/Lab/Bereket_SEA_AD__SoniaHuntingtonAnalysis/Sonia_Huntington_MERFISH_dataset'
SAVE_ROOT_PATH = r'/mnt/xuisebnas2/Lab/Bereket_SEA_AD__SoniaHuntingtonAnalysis/analysis_result/SoniaMERFISH_outs'
H5AD_PATH = r'/mnt/xuisebnas2/Lab/Bereket_SEA_AD__SoniaHuntingtonAnalysis/analysis_result/SoniaMERFISH_outs/SM_matched_adata_AGG_CGG.h5ad'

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
    ds = pq.read_table(fl, columns=['global_x','global_y','global_z','gene','cell_id', 'in_nuc'],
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
    # for each cell type compute the transcript based somatic clustering 
    
    ds_result = [] # full dataframe, subset of detected transcript 
    for icellSEL,e1,cortical_layer in tqdm(zip(task['icells'],task['celltype'],task['cortical_layer']), total = len(task['icells'])):
        try:
            ibest_genes = ibest_genes_dict[e1]
            # get the detected transcripts within the fov associated with the cell 
            fovs = cell_fovs.get(icellSEL,[]).to_numpy()
            if len(fovs) == 0:
                print(f'No transcript -- {e1}:{icellSEL}')
                continue
            fov_ds = ds.iloc[np.concatenate([fov_rows[x] for x in fovs])]
            # ID assigned to genes and cells 
            icell = fov_ds['cell_id'].values
            genes = fov_ds['gene'].values

            # count the number of genes assigned to the selected cells within the fov 
            gns_,cts = np.unique(genes[icell == icellSEL], return_counts = True)
            dict_cts = dict(zip(gns_,cts/np.sum(cts)))

            # get the count of ambient transcripts, transcripts not assigned to any cell (i.e. non-soma RNA)
            gns_,cts = np.unique(genes[icell == 'UNASSIGNED'],return_counts = True)
            dict_cts_bk = dict(zip(gns_,cts/np.sum(cts)))

            # calculate the enrichment of each genes, i.e. fold-change with respect to the non-somatic transcripts
            enrich = np.array([dict_cts[gn]/(dict_cts_bk.get(gn,0) + 1e-11) for gn in dict_cts])
            # keep only genes that show foldchange greater than 3 
            gns_kp = np.asarray(list(dict_cts.keys()))[enrich > 3]
            # also make sure the genes have above baseline expression in the cell type 
            gns_kp = np.intersect1d(gns_kp,ibest_genes)
            kp = np.isin(genes,gns_kp) # mask for the transcripts based on gene expression 
            # the spatial XYZ postion of the transcript spots
            Xall = fov_ds[['global_z','global_x','global_y']].values

            # consider only transcripts that are assigned to the cell or ambinent, this minimzes merging of close by cells
            cell_or_unassigned = (icell == 'UNASSIGNED') | (icell == icellSEL)
            keep_for_dbscan = kp & cell_or_unassigned
            Xall_kp_df = fov_ds[keep_for_dbscan] #  keep transcripts that are not accessed to other cells except the current cell.
            Xall_kp = Xall[keep_for_dbscan]
            X_cell_kp = Xall[(icell== icellSEL) & kp]
            X_bk = Xall[(icell == 'UNASSIGNED') & kp]
            
            # if the are fewer than N=5 points. KDTRee.query returns inf distances, so dth becomes inf,
            # and DBSCAN(eps=inf) raises InvalidParameterError. check this 
            N = 5
            if (len(X_cell_kp) <= N) | (len(X_bk) <= N):
                print(f'Too few transcripts ({len(X_cell_kp)}) - {e1}:{icellSEL}', flush=True)
                continue 
            
            # Find the nearest neighbor to each soma transcript of the selected cells 
            dd,ii = scipy.spatial.KDTree(X_cell_kp).query(X_cell_kp,N)
            dth = np.median(dd[:,-1]) # median distance of each cellular transcript from the other celluar transcripts 
            dd,ii = scipy.spatial.KDTree(X_bk).query(X_bk,N) # find the nearest neighbor to each non-soma transcript 
            dth_bk = np.median(dd[:,-1])
                 
            # perform DBSCAN clustering 
            # cluster the transcript based on their density 
            from sklearn.cluster import DBSCAN
            dbscan = DBSCAN(eps = (dth + dth_bk)/2, min_samples = N)
            lab = dbscan.fit(Xall_kp).labels_
            # get the DBSCAN cluster label that contains most of the transcript using KDTree
            dd,ii = scipy.spatial.KDTree(Xall_kp).query(X_cell_kp)
            bd,cts = np.unique(lab[ii], return_counts = True)
            # exclude the background(noisy) cluster label (i.e. -1 ) from being selected 
            bd,cts = bd[bd != -1],cts[bd != -1]
            if len(bd) == 0: # skip if all clusters are noisy.
                continue
            best = bd[np.argmax(cts)]

            X = Xall_kp[best==lab] # get all the transcripts with the most dense DBSCAN cluster, 
                                    # which is most likly the **soma transcripts**
                                    # NOTE: this is based on transcript enriched in the soma. 
            Xall_kp_df = Xall_kp_df[best==lab]
            
            # include using all transcripts 
            dd,ii = scipy.spatial.KDTree(X).query(Xall)
            kpf  = dd<2
            Xall = Xall[kpf,:]
            Xall_df = fov_ds[kpf]
            # -----------------------
            # prepare as a dataframe 
            ds_result.append(Xall_kp_df.assign(cell=icellSEL, supertype=e1,cortical_layer = cortical_layer , patient = task['patient'] ,set='somatic_ds'))
            ds_result.append(Xall_df.assign(cell=icellSEL, cortical_layer = cortical_layer , patient = task['patient'], supertype=e1,set='all_ds'))
    
        except Exception as e:
            print(f'FAILED {task["patient"]} {e1}:{icellSEL} -> {e!r}', flush=True)  
            continue 

    # save the result into a paraquet file 
    if not ds_result:
        print(f'No results for {task["patient"]}/{task["sm_file"]}', flush=True)
        return
    out = f'{SAVE_ROOT_PATH}/density_based_clustering_fulldataset_celltype/{task["patient"]}_{os.path.splitext(task["sm_file"])[0]}.parquet'
    os.makedirs(os.path.dirname(out),exist_ok=True)
    res = pd.concat(ds_result, ignore_index = True)
    res[['supertype', 'cortical_layer', 'patient', 'set']] = res[['supertype', 'cortical_layer', 'patient', 'set']].astype('category')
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
    for e1 in celltype_list:
        keep_cells = adata.obs['cluster_names'] == e1
        lfc =  Xs[(keep_cells).values].mean(0) - Xs[(~keep_cells).values].mean(0) # compare with other cell types
        ibest_genes[e1] = all_genes[lfc > 0.5]
        # if no selected genes, pick top 100 genes with postive lfc
        if not len(ibest_genes[e1]):
            ibest_genes[e1] = all_genes[(lfc > 0) & (lfc >= np.sort(lfc)[-100])]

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
    # keep only cells with CAG value 
    keep = (adata.obs['cluster_names'] != '') & (~adata.obs['CAG'].isna())
    obs = adata.obs[keep]
    # Bin/digitize the CAG_length 
    bin_sz = 10
    obs['CAG_bins'] = bin_sz*(obs['CAG_mut'].values//bin_sz) # bin the CAG length into segment of length 10

    # +++ sample cells 
    # sample from each sample and each CAG bin values so that we the whole CAG length specturm
    # Note, we are only sampling cells that have CAG repeat length quantified 
    sampled = (obs.sample(frac=1, random_state=7) # frac=1 means "sample 100% of the rows", so this just shuffles all rows into a random order
               .groupby(['parquet_fl','patient','cluster_names','spatial_module_annot','CAG_bins'], observed = True) # groups the shuffled cells by section file, cell type and spatial module. Each group is one combination, observed = True keeps only combination that actually contain cells
               .head(100)) # This keeps the first 100 rows of each group, a group with fewer than 100 cells keeps all its cells.
               # NOTE: sampled is a *single DataFrame, not a list of groups. it is concatenation of sampled rows of  obs
               #  it index holds the sampled cell IDs, it still has cluster_names, spatial modules_annot and parquet_fl
    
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
            'patient':df['patient'].to_numpy()[0], # since they are the same kept just one string
            'CAG_bin':df['CAG_bins'],
            
        })
    
    return tasks, ibest_genes

def out_path(task):
    return f'{SAVE_ROOT_PATH}/density_based_clustering_fulldataset_celltype/{task["patient"]}_{os.path.splitext(task["sm_file"])[0]}.parquet'

if __name__ == '__main__':
    tasks,ibest_genes = prepare_tasks_SoniaMERFISH()
    tasks = [t for t in tasks if not os.path.exists(out_path(t))] # excluded tasks already completed. 
    sm_dir = ROOT_DATA_PATH + os.sep + 'Sonia_Huntington_MERFISH_SM' + os.sep 
    tasks.sort(key=lambda t: os.path.getsize(sm_dir + t['sm_file']), reverse=True) # sort so that biggest file get processed first
    print('Running tasks...')
    with ProcessPoolExecutor(max_workers=2, max_tasks_per_child=1) as ex:
        futs = {ex.submit(process_sections, t, ibest_genes): t['sm_file'] for t in tasks}
        for f in as_completed(futs):
            try: f.result()
            except Exception as e: print(f'TASK FAILED {futs[f]}: {e!r}', flush=True)    
    # with mp.Pool(processes=2,maxtasksperchild=1) as pool:
    #     pool.map(partial(process_sections, ibest_genes_dict = ibest_genes), tasks, chunksize=1)
    print('DONE!')


