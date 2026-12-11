
1. quantifiy the volume size cell across cell type, across cortical layer across conditions. 
2. quantify the distribution of transcripts. across cell types, across cortical layer across conditions. 
    - eventhough we have only have marker genes we check if there is a trend in the of transcripts across the segmented mask. distance from soma order/ nuclus border. 
    - if possible ask for cell mask quantify relative to that. 

### TO-DO:

**Analysis-1**: Sonia paper showed that CAG repeate agrees with the vurnerablity of L5–6 NP and L6b neurons. Test if their is a volume change between these neurons in the control vs HD samples and if it correlates the CAG aggregate.
**Analysis-2**: somatic transcript distbution (especialy HTT transcripts, DNA damage/ repair related genes). Between neurons in the control sample, neuron in HD with CAG repeat, neurons with aggregate. 
    - "To determine whether HTT expression levels are predictive of the differential vulnerability observed across the different neuronal subtypes, we quantified HTT transcript levels per cell in the control cortex. Although expression levels varied across neuronal subtypes, HTT transcript abundance per cell type did not correlate with the degree of neuronal loss observed in HD cortex (ρ = 0.11, p = 0.69) (Figure 2K), suggesting that HTT expression is not a primary determinant of selective vulnerability."
**Analysis-3**: cell soma or cellular transcript change relative to distance from Huntigton inclusions.
    - First, get the centriod of the aggregates based on the values adata.obs[['Agg_x','Agg_y']]
    - using KDTree get the distance of each cell from the nearest aggregate centriod. Have some threshold
    - Then bin the distance and get samples cells from each bin. And quantify their soma size and soma transcript distribution.

NOTE: CAG is also measured in control samples also.



###  cytoplasmic/soma segmentation from Sonia et.al 2026

Cell Segmentation
Cell boundaries were determined in 3 dimensions (3D) using Cellpose v294. First, for each z-slice image, a 2D segmentation mask was generated using the DAPI channel with Cellpose’s “dapi” model, after flat-field correcting, deconvolving the DAPI image, and subtracting the signal in channel 546 nm (mostly lipofuscin). Cells were then linked between adjacent z-slices to create a 3D segmentation. Nuclear masks were expanded by 3.25 μm within the perinucleus, and those transcripts were assigned to the nearest nucleus. To segment proximal transcript-defined cytoplasm of neurons, initial Cellpose segmentations were improved using the contextual information already present in the transcript point clouds, using an iterative expectation–maximization (EM) algorithm. At the initial step, the gene frequency for all current cell segmentations was calculated, as well as the gene expression neighborhood for each currently unassigned transcript. Additionally, a background gene expression was calculated using all unassigned transcripts. Then, at each time step, the Euclidean distances were calculated for each transcript neighborhood to the gene expression of the closest cell and to the background. The gene expression distance was then combined with the physical Euclidean distance to the closest cell and the background, and then each transcript is either assigned to a cell or kept assigned to the background during the maximization step. Gene expressions are then recalculated for each cell segmentation, and then the algorithm continues to iterate until equilibrium, when no new transcripts are assigned to a cell.


#### Implementation notes of the EM algorithm: 
**Check this before building anything:** the `cell_id` column in the parquet files may already be the output of this algorithm. The paper describes the pipeline that produced those files: Cellpose nuclei, then a 3.25 µm expansion, then EM. If so, the transcripts assigned to a cell already include the EM-grown cytoplasm. Re-running the algorithm would then only be worth it if you change its settings.

You can test this on a 09_07 file, where `in_nuc` is valid. Measure how far each cell's assigned transcripts lie from its nucleus (the hull of its `in_nuc==1` transcripts).
- **Many beyond 3.25 µm:** the EM step has already been applied.
- **A sharp cutoff near 3.25 µm:** only the expansion was applied, and implementing the EM step adds something.

## What the algorithm does

It grows each cell outward one step at a time. At each step, an unassigned transcript joins a cell if it lies close to that cell **and** the transcripts around it look like that cell's gene mix rather than the background's.

1. **Starting cells.** Cellpose finds the nuclei in 3D from DAPI. Each nucleus mask is expanded by 3.25 µm, and transcripts in that zone go to the nearest nucleus. Everything else is unassigned.
2. **Profiles.**
   - Each cell gets a gene-frequency profile from its assigned transcripts.
   - The background gets one profile from all unassigned transcripts.
   - Each unassigned transcript gets a **neighbourhood profile**: the genes of the transcripts around it. This smooths out the noise of judging one transcript by its single gene.
3. **Cost of each option.** For each unassigned transcript:
   - **Expression distance:** Euclidean distance from its neighbourhood profile to (a) the nearest cell's profile and (b) the background profile.
   - **Physical distance:** distance to that nearest cell, and to the background.
   - The two are combined into one cost for "join the cell" and one for "stay background".
4. **Assignment.** Each transcript takes whichever option costs less. This is a hard yes/no, not a probability.
5. **Update and repeat.** Cell profiles are recomputed from their new transcripts. The loop repeats until no new transcripts are assigned. Cells only grow and never lose transcripts.

### How it differs from the EM script I wrote

| | Paper | My 2-component EM |
|---|---|---|
| Competitors | Every cell plus the background; a transcript can only join its nearest cell | One cell vs. the background |
| Shape | None; it grows along the transcripts, so it can follow cell processes | A single ellipsoid |
| Evidence per transcript | The genes of its neighbourhood | Its own gene only |
| Assignment | Hard assignment (in or out) | Probability (soma if > 0.5) |
| Cell profile | Re-learned each step | Kept fixed |

Its weak point is the one I hit with variant A: re-learning the profile while growing can make a cell drift toward the background. Three things limit that:
- The neighbourhood smoothing.
- The physical-distance penalty.
- The fact that a transcript can only join a cell when it lies next to it.

### What the paper leaves unspecified
You will have to choose and tune these:
- **Neighbourhood definition:** k nearest neighbours (for example k = 20) or a fixed radius.
- **Distance measure:** plain Euclidean distance on raw frequencies is dominated by highly expressed genes. I suggest Hellinger distance: take the square root of the frequencies, then use Euclidean distance.
- **Weighting:** how the expression and physical distances are combined (a weight λ), and what "physical distance to background" means. A constant is the simplest choice.
- **Distance to a cell:** to its centroid or to its nearest assigned transcript. The nearest transcript is better, because it makes the cell grow outward from its edge.
- **Safety limits:** a maximum step per iteration and a maximum total distance from the nucleus.

## How to implement it efficiently for your data

### 1. Don't run it on whole sections; use windows around the sampled cells
Sections have 0.5–1.2 billion transcripts. Precomputed neighbourhoods at k = 20 would alone be over 20 billion indices for the largest file.

Instead, reuse what the DBSCAN script already does:
- For each of the 21k sampled cells, take a box of about 30 µm around it.
- Include **all** cells' transcripts in the box, not just the target cell's, so that neighbours compete for transcripts.
- Run the algorithm and keep only the target cell's result. Discard the neighbours' results; their own windows would be centred elsewhere.

Each window holds roughly 10⁵ transcripts, so a cell should take well under a second. You can keep the existing setup: FOV grouping, integer gene codes, and the ProcessPoolExecutor.

### 2. Compute the neighbourhoods once
Positions never change; only labels do. So query the k nearest neighbours once, and turn their gene codes into a sparse transcript × gene matrix `H`.

### 3. Use the Hellinger trick so you never build a dense matrix
If both the profiles and `H` are square-rooted frequencies, every row has length 1. The squared distance then simplifies to **d² = 2 − 2·(h·p)**.

That means you only need one dot product per transcript, taken over at most k genes. For the cells, that is a gather of `P[cell, gene]`; for the background, it is a sparse matrix–vector product.

### 4. Find the nearest cell with a bounded KD-tree query
Build a tree on the assigned transcripts and query each unassigned transcript with `distance_upper_bound = r_step`. This gives both the nearest cell and the growth limit per step.

### 5. Update profiles with `np.bincount`
Use a combined index `cell*G + gene`, as the current script already does. The background profile is a single bincount.

### Code sketch (untested)
```python
import numpy as np, scipy.sparse as sp
from scipy.spatial import cKDTree

def em_cytoplasm(X, g, lab, G, k=20, r_step=1.5, lam=0.5, max_iter=30):
    """X (n,3) µm, g (n,) int gene codes, lab (n,) cell index 0..C-1 or -1 = unassigned."""
    n = len(X)
    _, nb = cKDTree(X).query(X, k=k)                         # fixed neighbourhoods (includes self)
    H = sp.csr_matrix((np.ones(n * k, np.float32),
                       (np.repeat(np.arange(n), k), g[nb].ravel())), shape=(n, G))
    H.sum_duplicates(); H.data = np.sqrt(H.data / k)         # Hellinger: unit-norm rows
    lab = lab.copy()
    for it in range(max_iter):
        A = lab >= 0; iA = np.flatnonzero(A); U = np.flatnonzero(~A)
        C = lab.max() + 1
        P = np.bincount(lab[A] * G + g[A], minlength=C * G).reshape(C, G).astype(np.float32)
        P = np.sqrt(P / P.sum(1, keepdims=True).clip(1))     # cell profiles
        pb = np.bincount(g[U], minlength=G).astype(np.float32)
        pb = np.sqrt(pb / pb.sum())                          # background profile
        d, j = cKDTree(X[iA]).query(X[U], distance_upper_bound=r_step)
        ok = np.isfinite(d)
        u, c, d = U[ok], lab[iA[j[ok]]], d[ok]               # candidates + their nearest cell
        Hu = H[u]
        rows = np.repeat(np.arange(len(u)), np.diff(Hu.indptr))
        dot_c = np.bincount(rows, Hu.data * P[c[rows], Hu.indices], minlength=len(u))
        dot_b = Hu @ pb
        cost_c = (2 - 2 * dot_c) + lam * d / r_step          # expression + physical distance
        cost_b = (2 - 2 * dot_b) + lam                       # background: constant physical cost
        new = cost_c < cost_b
        if not new.any():
            break                                            # equilibrium: no new assignments
        lab[u[new]] = c[new]
    return lab
```

The inputs map onto your data like this:
- `lab` starts from the parquet `cell_id`, converted to integer codes, with `UNASSIGNED` set to −1.
- If you want to rebuild the starting cells the paper's way, start from the `in_nuc==1` transcripts dilated by 3.25 µm instead. That is only possible in the 09_07 batch, because `in_nuc` is not a valid flag in 08_03.

### 6. Tune it against things you can measure
- **λ (the weighting) and r_step:** choose them by agreement with `volm` and by how much of the nucleus ends up inside the cell. These are the same checks used in the EM test.
- **Maximum distance from the nucleus:** add a cap, for example 15 µm, so a cell can't keep growing along a band of unassigned transcripts.

I can build this as a third script and run it on the same 50 H5 cells, so it can be compared side by side with DBSCAN and the 2-component EM. First run the `cell_id` check above, to confirm it isn't re-doing the paper's own step.