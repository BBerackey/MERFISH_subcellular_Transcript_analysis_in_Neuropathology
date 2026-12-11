# run in rapid-scanpy env 
import numpy as np
import pandas as pd
import glob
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
from scipy.sparse.csgraph import dijkstra

# Get the list of donors 
ROOT_DATA_PATH = r'/mnt/xuisebnas2/Lab/Bereket_SEA_AD__SoniaHuntingtonAnalysis/Sonia_Huntington_MERFISH_dataset'
SAVE_ROOT_PATH = r'/mnt/xuisebnas2/Lab/Bereket_SEA_AD__SoniaHuntingtonAnalysis/analysis_result/SoniaMERFISH_outs'
H5AD_PATH = r'/mnt/xuisebnas2/Lab/Bereket_SEA_AD__SoniaHuntingtonAnalysis/analysis_result/SoniaMERFISH_outs/SM_matched_adata_AGG_CGG.h5ad'

# DBSCAN seeding -> EM refinement parameters
SEED_BETA = .25        # eps = dth + SEED_BETA*(dth_bk - dth): 0 = cell density (tight core), 0.5 = old DBSCAN midpoint
SEED_MIN_SAMPLES = 5    # DBSCAN min_samples, also the k-th neighbour used for the density estimates
MIN_NUC = 10            # nuclear transcripts a segmented nucleus needs inside a cluster to count as an anchor
MIN_SEED = 100          # minimum target seed size (transcripts) for a usable EM profile
MIN_CLUSTER = 50        # DBSCAN clusters smaller than this are noise blobs, not competing cells
ANUCLEAR_SEEDS = False  # keep DBSCAN clusters without a segmented nucleus as competitors (False: they are usually
                        # process fragments and would block the target's growth along its own process)
DROP_BLANK = True       # remove blank-barcode transcripts before seeding / EM
SCORE_MODE = 'hellinger'    # 'geodesic' : path cost through the transcript graph (follows processes)  -> geodesic_assign
                           # 'hellinger': k-neighbourhood profile vs cell/background profiles      -> em_cytoplasm
                        # 'enrich'   : per-gene log-enrichment (cell vs background), averaged over K_S nearest transcripts
PHYS_MODE = 'frac'      # 'hellinger' physical term: 'dist' = distance to cell edge vs constant background cost
                        #                            'frac' = share of the k neighbours in the cell vs unassigned (smoothness prior)
K_S = 8                 # 'enrich': neighbours averaged (small, so a thin process is not averaged away)
TAU = 0.0               # 'enrich': mean log-enrichment needed to join (0 = more likely cell than background; raise to trim noise)
ALPHA = 50              # 'enrich': prior strength (in transcripts) shrinking each cell's gene frequencies toward background
R_FAR = 3.0             # 'enrich': max gap (µm) a clearly cell-like transcript may bridge; None = off (only r_step)
TAU_FAR = np.log(2)     # 'enrich': mean log-enrichment needed to bridge a gap larger than r_step
# 'geodesic' parameters
GEO_K_GRAPH = 10        # neighbours per transcript in the transcript graph
GEO_K_S = 8             # neighbours averaged for each transcript's cell-likeness score s
GEO_GAMMA = 3.0         # step penalty q = exp(-GEO_GAMMA*(s - GEO_TAU)): how sharply cell-likeness lowers the cost
GEO_TAU = 0.5           # log-enrichment at which a step costs its plain length (q = 1); lower = more growth
GEO_Q_MAX = 4.0         # cap on the penalty of background-like steps: lets short gaps along a process be bridged
GEO_BUDGET = 20.0       # max path cost (µm-equivalent) from the seed: ~GEO_BUDGET/GEO_Q_MAX µm of pure background gap
GEO_KEEP_S = 0.0        # reached transcripts are kept only if s > GEO_KEEP_S (gap transcripts are not added)
GEO_N_ITER = 2          # re-estimate profiles from the assignment and re-run
GEO_MAX_GROW = 40       # hard limit (µm) from the seeds





def em_cytoplasm(X, g, lab, G, bg = None, k=100, r_step=1.5, lam=0.5,lam2 = 0.1, max_iter=30, max_grow = 10, r_bg = None, k0 = 30, tag = '',
                 margin = -0.5,score=SCORE_MODE, k_s=K_S, tau=TAU, alpha=ALPHA, r_far=R_FAR, tau_far=TAU_FAR, phys=PHYS_MODE):
    """X (n,3) µm, g (n,) int gene codes, lab (n,) cell index 0..C-1 or -1 = unassigned., max_grow the distance for max expansion
    phys ('hellinger' only): 'dist' physical cost = lam*d/r_step for the cell vs a constant for the background;
         'frac' physical cost = lam*(1 - share of the k neighbours in cell c) vs lam*(1 - share unassigned).
         Candidates are still limited to transcripts within r_step of a cell in both modes.
    r_bg (µm): distance from the ORIGINAL cell at which background wins when expression is tied (default max_grow/2)
    k0: number of nearest original transcripts searched to find the distance to the candidate's own cell
    score: 'hellinger' (neighbourhood profile similarity) or 'enrich' (per-gene log-enrichment of cell vs background).
    'enrich' only: k_s neighbours averaged, tau join threshold, alpha prior strength,
                   r_far / tau_far let clearly cell-like transcripts bridge gaps up to r_far µm"""
    assert score in ('hellinger', 'enrich')
    assert phys in ('dist', 'frac')
    bridge = score == 'enrich' and r_far is not None and r_far > r_step
    if r_bg is None:
        r_bg = max_grow / 2
    n = len(X)
    _, nb = cKDTree(X).query(X, k=k if score == 'hellinger' else k_s)   # fixed neighbourhoods (includes self), sorted
    lab = lab.copy()
    lab0 = lab.copy()  
    if score == 'hellinger':
        #   H = sp.csr_matrix((np.ones(n * k, np.float32), # 1D vector which is concat of all  k neighbor for each transcript, each neighor is 1 count
        #                    (np.repeat(np.arange(n), k), g[nb].ravel())), # these are row and col index 
        #                      shape=(n, G)
        #                      )
        #   H.sum_duplicates() # sum entires that share the same (row,col)
        #   H.data = np.sqrt(H.data / k)         # Hellinger: unit-norm rows
        #                               # original (segmentation) labels, never updated
        # build the compostion matrix only from the background neighbors 
        iU0 = np.flatnonzero(lab0 < 0)
        _, nbU = cKDTree(X[iU0]).query(X[iU0], k = k)
        H = sp.csr_matrix((np.ones(len(iU0) * k, np.float32),
                            (np.repeat(iU0,k), g[iU0[nbU]].ravel())),
                            shape = (n,G)
                            )
        H.sum_duplicates()
        H.data = np.sqrt(H.data / k)

    i0 = np.flatnonzero(lab0 >= 0)
    tree0 = cKDTree(X[i0])                           # tree of ORIGINAL cell transcripts
    d0, _ = tree0.query(X, distance_upper_bound=max_grow)
    can_join = np.isfinite(d0)                      # within max_grow of the ORIGINAL cells
    cost_bg_dist = lam * r_bg / max_grow             # background physical cost (constant)
    
    # compute the background once. 
    U = np.flatnonzero(bg if bg is not None else lab < 0)
    cnt_b = np.bincount(g[U], minlength=G).astype(np.float32)

    # neighrhood based on only unassigned transcript 


    for it in range(max_iter):
        A = lab >= 0; iA = np.flatnonzero(A); U = np.flatnonzero(~A)
        C = lab.max() + 1 # number of cells within the window
        cnt = np.bincount(lab[A] * G + g[A], minlength=C * G).reshape(C, G).astype(np.float32) # count per cell
        d, j = cKDTree(X[iA]).query(X[U], distance_upper_bound=r_far if bridge else r_step)
        ok = np.isfinite(d) & can_join[U]
        u, c, d = U[ok], lab[iA[j[ok]]], d[ok]               # candidates + their nearest cell

        if score == 'enrich':
            pb = (cnt_b + 1) / (cnt_b.sum() + G)                                  # background gene frequencies
            Pc = (cnt + alpha * pb) / (cnt.sum(1, keepdims=True) + alpha)         # cell frequencies, shrunk to background
            LR = np.log(Pc) - np.log(pb)                                          # (C, G) log-enrichment per cell
            s_u = LR[c[:, None], g[nb[u]]].mean(1)          # mean enrichment over k_s nearest transcripts (incl. self)
            if bridge:                                      # beyond r_step only clearly cell-like transcripts
                far_ok = (d <= r_step) | (s_u > tau_far)
                u, c, d, s_u = u[far_ok], c[far_ok], d[far_ok], s_u[far_ok]
            # gap cost saturates at r_step: bridged transcripts already passed the stricter tau_far test
            cost_c = -s_u + lam * np.minimum(d, r_step) / r_step   # enrichment + gap to the current cell edge
            cost_b = -tau + cost_bg_dist                    # background: threshold + constant physical cost
            new = cost_c < cost_b
            if not new.any():
                print(f'EM-converged at {it} iterations')
                break
            lab[u[new]] = c[new]
            continue

        P = np.sqrt(cnt / cnt.sum(1, keepdims=True).clip(1))     # cell profiles
        pb = np.sqrt(cnt_b / cnt_b.sum())                        # background profile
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
            
            cost_c = (2 - 2*dot_c) + lam * d / r_step + lam2 * dc / max_grow
            
        if phys == 'frac':
            # label-smoothness prior: share of the candidate's k neighbours (self excluded) already in cell c / unassigned
            L = lab[nb[u, 1:]]
            f_c = (L == c[:, None]).mean(1)
            f_b = (L < 0).mean(1)
            cost_c = (2 - 2 * dot_c) + lam * (1 - f_c) + margin # margin of how much similar a transcript should be to a cell
                                                                # negative value more unassigned transcripts will be incorporated  
                                                                # postive value more simialr less transcripts get assigned.
            cost_b = (2 - 2 * dot_b) + lam * (1 - f_b)
        else:
            cost_c = (2 - 2 * dot_c) + lam * d / r_step       # expression + distance from original cell
            cost_b = (2 - 2 * dot_b) + cost_bg_dist              # background: constant physical cost
        new = cost_c < cost_b
        # testing save dot_c and dot_b to quickly check the distribution 
        if not new.any():
            print(f'EM-converged at {it} iterations')
            break                                            # equilibrium: no new assignments
        lab[u[new]] = c[new]
    # save the final optimized value 
    if False:
        np.save(rf'/mnt/xuisebnas2/Lab/Bereket_SEA_AD__SoniaHuntingtonAnalysis/analysis_result/SoniaMERFISH_outs/debugging/dot_b_{tag}.npy',dot_b, allow_pickle = True)
        np.save(rf'/mnt/xuisebnas2/Lab/Bereket_SEA_AD__SoniaHuntingtonAnalysis/analysis_result/SoniaMERFISH_outs/debugging/dot_c_{tag}.npy',dot_c, allow_pickle = True)

    return lab

def geodesic_assign(X, g, lab, G, prof=None, nuc=None, k_graph=GEO_K_GRAPH, k_s=GEO_K_S, gamma=GEO_GAMMA,
                    tau=GEO_TAU, q_max=GEO_Q_MAX, budget=GEO_BUDGET, keep_s=GEO_KEEP_S, alpha=ALPHA,
                    n_iter=GEO_N_ITER, max_grow=GEO_MAX_GROW):
    """Assign transcripts to cells by the cheapest path from each cell's seed through the transcript graph.
    X (n,3) µm; g (n,) gene codes; lab (n,) seed labels 0..C-1 / -1.
    prof (n,) labels (same 0..C-1 space) of transcripts used for the cell expression profiles, e.g. the segmented cell
         mapped onto its seed; -1 = not used. None -> profiles from the current assignment only.
    nuc  (n,) bool: nuclear transcripts are left out of the profiles (nuclear-retained RNAs are not what processes carry).
    Each step i->j costs |x_i - x_j| * (q_i + q_j)/2 with q = clip(exp(-gamma*(s - tau)), max=q_max), where s is the
    mean log-enrichment (cell c vs unassigned) of the k_s transcripts nearest each node. Cell-like runs are cheap,
    background is expensive but bounded, so a process can be followed across short gaps.
    A transcript goes to the cell with the lowest path cost if that cost < budget and s > keep_s, else -1.
    Returns (labels, cost of the assigned cell per transcript)."""
    n = len(X); tree = cKDTree(X)
    dg, ng = tree.query(X, k=k_graph + 1); dg, ng = dg[:, 1:], ng[:, 1:]      # drop self
    i = np.repeat(np.arange(n), k_graph); j = ng.ravel(); L = dg.ravel()
    a, b = np.minimum(i, j), np.maximum(i, j)
    _, first = np.unique(a.astype(np.int64) * n + b, return_index=True)     # undirected, unique edges
    a, b, L = a[first], b[first], L[first]
    _, nb = tree.query(X, k=k_s)
    nb = nb.reshape(n, -1)
    lab0 = lab.copy(); out = lab.copy(); C = int(lab0.max()) + 1
    far = np.zeros(n, bool)
    if max_grow is not None:
        d0, _ = cKDTree(X[lab0 >= 0]).query(X, distance_upper_bound=max_grow); far = ~np.isfinite(d0)
    for it in range(n_iter):
        pl = out.copy() if prof is None else np.where(prof >= 0, prof, out)   # profile labels
        if nuc is not None: pl[nuc] = -1                                     # cytoplasmic profile only
        P_ = pl >= 0
        cnt = np.bincount(pl[P_] * G + g[P_], minlength=C * G).reshape(C, G).astype(np.float64)
        cb = np.bincount(g[out < 0], minlength=G).astype(np.float64)
        pb = (cb + 1) / (cb.sum() + G)                                       # background gene frequencies
        Pc = (cnt + alpha * pb) / (cnt.sum(1, keepdims=True) + alpha)        # cell frequencies, shrunk to background
        LR = np.log(Pc) - np.log(pb)                                         # (C, G) log-enrichment
        D = np.full((C, n), np.inf, np.float32); S = np.empty((C, n), np.float32)
        for c in range(C):
            S[c] = LR[c][g[nb]].mean(1)                                      # cell-likeness for cell c
            q = np.minimum(np.exp(-gamma * (S[c] - tau)), q_max)
            W = sp.csr_matrix((L * (q[a] + q[b]) / 2 + 1e-6, (a, b)), shape=(n, n))
            D[c] = dijkstra(W, directed=False, indices=np.flatnonzero(lab0 == c), min_only=True, limit=budget)
        best = D.argmin(0); ar = np.arange(n); dmin = D[best, ar]
        out = np.where((dmin < budget) & (S[best, ar] > keep_s) & ~far, best, -1)
        out[lab0 >= 0] = lab0[lab0 >= 0]                                      # seeds keep their label
    return out, np.where(out >= 0, dmin, np.inf)

def dbscan_seeds(X, seg, in_nuc, tgt_seg, beta=SEED_BETA, N=SEED_MIN_SAMPLES, min_nuc=MIN_NUC, min_cluster=MIN_CLUSTER,
                 anuclear=ANUCLEAR_SEEDS):
    """DBSCAN soma cores for ALL cells in the window, split by segmented nuclei.
    X (n,3) µm; seg (n,) local segmentation label (-1 = unassigned); in_nuc (n,) bool; tgt_seg: target's segmentation label.
    Returns lab (n,) seed labels 0..C-1 / -1 (noise), tgt (target's seed label, -1 if not found), eps."""
    # density contrast: k-th neighbour distance inside the target cell vs in the unassigned space
    Xc, Xb = X[seg == tgt_seg], X[seg < 0]
    if len(Xc) <= N or len(Xb) <= N:
        return None, -1, np.nan
    dth = np.median(cKDTree(Xc).query(Xc, N)[0][:, -1])
    dth_bk = np.median(cKDTree(Xb).query(Xb, N)[0][:, -1])
    if dth_bk <= dth:                                    # no density contrast -> DBSCAN can't find a core
        return None, -1, np.nan
    eps = dth + beta * (dth_bk - dth)
    lab = DBSCAN(eps=eps, min_samples=N).fit(X).labels_.astype(np.int64)

    # split clusters that contain more than one segmented nucleus (merged touching somata)
    nuc_idx = np.flatnonzero((lab >= 0) & in_nuc & (seg >= 0))
    M = int(seg.max()) + 1
    key = lab[nuc_idx] * M + seg[nuc_idx]                # (cluster, nucleus) pair per nuclear transcript
    ukey, cnt = np.unique(key, return_counts=True)
    ukey = ukey[cnt >= min_nuc]                          # nuclei with enough transcripts in that cluster
    ucl, ncl = np.unique(ukey // M, return_counts=True)
    nxt = lab.max() + 1
    for cl in ucl[ncl > 1]:
        ks = ukey[ukey // M == cl]
        members = np.flatnonzero(lab == cl)
        anc = nuc_idx[np.isin(key, ks)]                  # anchor transcripts of the nuclei in this cluster
        _, j = cKDTree(X[anc]).query(X[members])
        owner = seg[anc][j]                              # nearest nucleus = owner (Voronoi split)
        for s in ks[1:] % M:                             # first nucleus keeps the original label
            lab[members[owner == s]] = nxt; nxt += 1

    # drop small blobs (not cells), then compact labels to 0..C-1
    sz = np.bincount(lab[lab >= 0])
    lab[(lab >= 0) & (sz[lab.clip(0)] < min_cluster)] = -1
    if not anuclear:                                     # drop clusters with no nucleus anchor (process fragments)
        nn = np.bincount(lab[(lab >= 0) & in_nuc & (seg >= 0)], minlength=lab.max() + 1)
        lab[(lab >= 0) & (nn[lab.clip(0)] < min_nuc)] = -1
    A = lab >= 0
    _, lab[A] = np.unique(lab[A], return_inverse=True)

    # target seed: cluster holding most of the target's nuclear transcripts, else most of its transcripts
    t = (seg == tgt_seg) & (lab >= 0)
    tn = t & in_nuc
    src = lab[tn] if tn.any() else lab[t]
    tgt = np.bincount(src).argmax() if src.size else -1
    return lab, tgt, eps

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
    # nuc       = ds['in_nuc'].to_numpy() > 0 # since in_nuc is not consistent across datasets
                                            # i will replace it with ds['cell_id'] != 'UNASSIGNED'
    nuc       = (ds['cell_id'] != 'UNASSIGNED').to_numpy()
    is_blank  = (gene_cat.str.contains('blank', case=False) if DROP_BLANK
                 else np.zeros(G, bool))                                        # per gene code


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
            lo,hi = Xall[is_cell].min(0) - 50,Xall[is_cell].max(0) + 50 # 100 um windown
            keep = ((Xall >= lo) & (Xall <= hi)).all(axis=1) & ~is_blank[genes]
            Xall = Xall[keep]
            genes = genes[keep]
            icell = icell[keep]
            in_nuc = nuc[rows[keep]]

            # icells is codes index based on the unique cell-id on the full section.
            # Restrict it to only reflect the unique index within the local window
            A = icell >= 0
            u_codes,icell[A] = np.unique(icell[A], return_inverse = True)
            tgt_seg = np.searchsorted(u_codes, cell_cat.get_loc(icellSEL))  # target's local segmentation label

            # DBSCAN seeds for every cell in the window (competitors), split by nuclei
            seed, tgt, eps = dbscan_seeds(Xall, icell, in_nuc, tgt_seg)
            if seed is None or tgt < 0:
                print(f'No DBSCAN seed -- {e1}:{icellSEL}', flush=True)
                continue
            n_seed = int((seed == tgt).sum())
            if n_seed < MIN_SEED:
                print(f'Seed too small ({n_seed}) -- {e1}:{icellSEL}', flush=True)
                continue

            if SCORE_MODE == 'geodesic':
                # profiles from each segmented cell's cytoplasm, mapped onto the seed that overlaps it most
                ms = (icell >= 0) & (seed >= 0); Ms = int(icell.max()) + 1; Cs = int(seed.max()) + 1
                ov = np.bincount(icell[ms] * Cs + seed[ms], minlength=Ms * Cs).reshape(Ms, Cs)
                seg2seed = np.where(ov.max(1) > 0, ov.argmax(1), -1)
                prof = np.where(icell >= 0, seg2seed[icell.clip(0)], -1)
                lab_em, cost = geodesic_assign(Xall, genes, seed, G, prof=prof, nuc=in_nuc)
            else:
                lab_em = em_cytoplasm(X = Xall,g = genes, lab = seed,bg = icell < 0,
                                       G = G, r_step = 3.5, max_iter=200, tag = e1, lam=0.15,max_grow = 100,
                                       margin = -0.005 ,score=SCORE_MODE)
                cost = np.full(len(lab_em), np.nan)
            keep_tgt = lab_em == tgt
            r = rows[keep][keep_tgt]
            X_df = pd.DataFrame({
                    'global_x': x[r], 'global_y': y[r], 'global_z': z[r],
                    'gene': ds['gene'].values[r], 'in_nuc': ds['in_nuc'].values[r],
                    'in_seed': seed[keep_tgt] == tgt,          # in the DBSCAN core
                    'em_added': seed[keep_tgt] != tgt,         # gained by EM (was DBSCAN noise)
                    'in_seg': icell[keep_tgt] == tgt_seg,      # in the original segmentation of this cell
                    'path_cost': cost[keep_tgt],               # 'geodesic': path cost from the seed (0 = seed)
                     })

            ds_result.append(X_df.assign(em_cell=icellSEL, supertype=e1,cortical_layer = cortical_layer ,CAG_mut = CAG_,
                                         patient = task['patient'], dbscan_eps = eps, n_competitors = int(seed.max())))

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
    manual_selected_cells = ['Conv_zscan__199_19900128-3-3-1-1',
 'Conv_zscan__192_19200101-3-3-1-1',
 'Conv_zscan__192_19800108-3-3-1-1',
 'Conv_zscan__198_19900155-3-3-1-1',
 'Conv_zscan__192_19200088-3-3-1-1', 'Conv_zscan__133_13300145-3-3-1-1', 'Conv_zscan__152_15200047-3-3-1-1',
 'Conv_zscan__198_19900087-3-3-1-1', 'Conv_zscan__133_13300143-3-3-1-1', 'Conv_zscan__037_3700113-3-3-1-1',
 'Conv_zscan__133_13300127-3-3-1-1',
 'Conv_zscan__199_19900086-3-3-1-1',
 'Conv_zscan__192_19800127-3-3-1-1','Conv_zscan__133_13300022-3-3-1-1','Conv_zscan__037_3700037-3-3-1-1',
 'Conv_zscan__133_13300164-3-3-1-1',
 'Conv_zscan__192_19200099-3-3-1-1',
 'Conv_zscan__133_13300021-3-3-1-1',
 'Conv_zscan__133_13300223-3-3-1-1',
 'Conv_zscan__198_19900157-3-3-1-1',
 'Conv_zscan__134_13400069-3-3-1-1',
 'Conv_zscan__037_3700029-3-3-1-1',
 'Conv_zscan__152_15200093-3-3-1-1',
 'Conv_zscan__192_19200037-3-3-1-1',
 'Conv_zscan__192_19200110-3-3-1-1',
 'Conv_zscan__037_3700038-3-3-1-1',
 'Conv_zscan__199_19900033-3-3-1-1',
 'Conv_zscan__134_13400067-3-3-1-1',
 'Conv_zscan__035_3500013-3-3-1-1',
 'Conv_zscan__037_3700112-3-3-1-1',
 'Conv_zscan__198_19800041-3-3-1-1',
 'Conv_zscan__089_8900049-3-3-1-1',
 'Conv_zscan__089_8900102-3-3-1-1',
 'Conv_zscan__035_3500096-3-3-1-1',
 'Conv_zscan__035_3500112-3-3-1-1',
 'Conv_zscan__133_13300165-3-3-1-1',
 'Conv_zscan__093_9300061-3-3-1-1',
 'Conv_zscan__134_13400080-3-3-1-1',
 'Conv_zscan__089_8900048-3-3-1-1',
 'Conv_zscan__133_13300011-3-3-1-1']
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
    return f'{SAVE_ROOT_PATH}/density_based_clustering_fulldataset_celltype_DBSCAN_EM_{SCORE_MODE}/{task["patient"]}_{os.path.splitext(task["sm_file"])[0]}.parquet'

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
            futs = {ex.submit(run_task, t): t['sm_file'] for t in tasks}
            for f in as_completed(futs):
                try: f.result()
                except Exception as e: print(f'TASK FAILED {futs[f]}: {e!r}', flush=True)    
    print('DONE!')
