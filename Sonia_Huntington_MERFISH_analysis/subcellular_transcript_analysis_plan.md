**Disease-associated changes in the subcellular distribution of transcripts in Huntington’s disease (HD) are biologically plausible, and investigating them using MERFISH could be a promising research direction.**

Most single-cell and single-nucleus transcriptomic studies of Huntington’s disease focus on changes in gene expression, cell-type abundance and transcriptional states. However, a gene could maintain a relatively stable expression level while its transcripts undergo substantial redistribution within the cell.

For example, the same gene within the same neuronal subtype could exhibit:

- Increased nuclear retention of transcripts.
- Reduced transport of transcripts from the soma to dendrites or axons.
- Perinuclear accumulation of transcripts.
- Altered spatial dispersion of transcripts throughout the cytoplasm.
- Redistribution associated with cellular stress, RNA granules or protein aggregation.

These changes could potentially precede detectable changes in total gene expression or neuronal loss.

Given your previous work on transcript-based soma volume quantification in the human basal ganglia, this would be a natural extension of your subcellular MERFISH analysis. Instead of focusing exclusively on cellular morphology, you could investigate **subcellular RNA organization as a potential indicator of disease progression and cellular vulnerability.**

## **1. Biological evidence supporting your hypothesis**

There is already experimental evidence supporting altered RNA localization in HD, particularly for HTT itself.

| Study                                                                                                                                                                         | Main finding                                                                                                               | Relevance to your project                                                                       |
| ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------- |
| [Nuclear Localization of Huntingtin mRNA Is Specific to Cells of Neuronal Origin (2018)](https://pubmed.ncbi.nlm.nih.gov/30184490/?utm_source=chatgpt.com)                    | Approximately 50% of wild-type HTT transcripts were nuclear in neuronal cells, compared with 10–20% in non-neuronal cells. | Establishes cell-type-specific RNA localization.                                                |
| [Mutant huntingtin messenger RNA forms neuronal nuclear clusters in rodent and human brains (2022)](https://pmc.ncbi.nlm.nih.gov/articles/PMC9707646/?utm_source=chatgpt.com) | Mutant HTT transcripts form nuclear RNA clusters.                                                                          | Direct evidence of disease-associated subcellular RNA organization.                             |
| [A Role for Huntington Disease Protein in Dendritic RNA Granules (2010)](https://pubmed.ncbi.nlm.nih.gov/20185826/?utm_source=chatgpt.com)                                    | Huntingtin participates in RNA granules, and its knockdown alters neuronal mRNA localization.                              | Suggests that genes other than HTT could undergo redistribution.                                |
| [Localization of BDNF mRNA with the Huntington's disease protein in rat brain (2010)](https://pmc.ncbi.nlm.nih.gov/articles/PMC2889995/?utm_source=chatgpt.com)               | BDNF mRNA associates with huntingtin and neuronal RNA transport machinery.                                                 | Supports a potential relationship between huntingtin dysfunction and RNA trafficking.           |
| [Nuclear RNA clusters are dynamic structural entities in Huntington’s disease (2026)](https://www.nature.com/articles/s42003-026-10419-1?utm_source=chatgpt.com)              | Mutant HTT nuclear RNA clusters associate with splicing machinery and occur predominantly in neurons rather than glia.     | Provides a mechanistic basis for investigating nuclear RNA retention and cell-type specificity. |

These studies support your hypothesis, but they do not establish that widespread gene-specific transcript redistribution occurs across human neuronal and glial populations in HD. That is the question your study could address.

## **2. Potential subcellular changes to investigate**

Transcripts of the same gene

Nucleus

Hypothetical redistribution patterns. Each cell contains the same number of detected transcripts. These are proposed phenotypes, not observed HD data.

I would investigate four principal mechanisms:

| Mechanism                                 | Expected spatial phenotype                         |
| ----------------------------------------- | -------------------------------------------------- |
| Impaired nuclear RNA export               | Increased nuclear-to-cytoplasmic transcript ratio  |
| Impaired intracellular RNA trafficking    | Redistribution toward the soma                     |
| Altered RNA granule organization          | Increased or decreased local transcript clustering |
| Cellular stress and morphological changes | Altered radial distribution and spatial dispersion |

Importantly, MERFISH provides a static measurement. It can identify redistribution consistent with these mechanisms, but cannot directly establish changes in RNA transport rates or distinguish altered transport from altered RNA degradation.

## **3. Genes I would prioritize**

I would perform an unbiased screen across all sufficiently expressed genes in the MERFISH panel, while prioritizing the following candidates.

| Gene category                      | Candidate genes                              | Biological rationale                                  |
| ---------------------------------- | -------------------------------------------- | ----------------------------------------------------- |
| Huntington's disease               | **HTT**                                      | Established nuclear RNA localization and clustering   |
| Synaptic function                  | CAMK2A, ARC, DLG4, MAP2, BDNF                | Neuronal RNA localization and local translation       |
| RNA-binding proteins               | STAU1, STAU2, FMR1, HNRNPA1, TDP-43 (TARDBP) | RNA processing and trafficking                        |
| Nuclear transport                  | RAN, NUP62, NUP98, XPO1                      | Nucleocytoplasmic transport machinery                 |
| HD-associated neuronal dysfunction | PDE10A, PPP1R1B, RGS9, DRD1, DRD2            | Striatal neuronal identity and dysfunction            |
| Astrocytes                         | AQP4, SLC1A2, SLC1A3, GFAP                   | Astrocytic homeostasis and structural remodeling      |
| Oligodendrocytes                   | **MBP**, PLP1, MOG                           | Myelination and RNA transport into cellular processes |
| Microglia                          | TREM2, APOE, P2RY12, TYROBP                  | Disease-associated cellular activation                |
| Nuclear reference genes            | MALAT1, NEAT1                                | Validation of nuclear localization                    |
| Cytoplasmic reference genes        | PPIB, HPRT1, ACTB                            | Baseline localization controls                        |

These are candidate genes, not genes that have all been demonstrated to redistribute in HD. Their availability in the MERFISH panel also needs to be confirmed.

For glial populations, I would particularly consider **MBP in oligodendrocytes**, given its well-established transport into cellular processes, and astrocytic transcripts associated with homeostasis and morphological remodeling.

## **4. How I would quantify transcript redistribution using MERFISH**

I would develop a framework called **differential subcellular transcript localization (DSTL) analysis**, analogous to differential gene expression (DGE) analysis.

### **A. Nuclear-to-cytoplasmic transcript distribution**

For each gene \\(g\\) and cell \\(i\\), calculate:

\\[ F\_{ig}^{nuc}=\frac{N\_{ig}^{nuc}}{N\_{ig}^{nuc}+N\_{ig}^{cyto}} \\]

However, because nuclear and soma volumes could themselves change during HD progression, I would also calculate a volume-normalized nuclear enrichment score:

\\[ E\_{ig}^{nuc}=\log_2\left( \frac{N\_{ig}^{nuc}/V_i^{nuc}} {N\_{ig}^{cyto}/V_i^{cyto}} \right) \\]

Use appropriate zero-count handling or count-based statistical models.

This would help distinguish genuine changes in transcript localization from changes in nuclear or cytoplasmic volume.

### **B. Radial transcript distribution**

This is particularly compatible with your previous subcellular MERFISH analysis.

#### **Example: radial distribution of the same gene**

Control

HD

Simulated example of a gene shifting toward the nucleus in HD.

For each transcript, quantify:

- Distance from the nuclear centroid.
- Signed distance from the nuclear boundary.
- Distance from the soma boundary.
- Normalized radial distance accounting for cell geometry.

I would particularly recommend **signed distance from the nuclear boundary**, since differences in nuclear size and irregular nuclear shape could confound centroid-based measurements.

Once you have generated the distribution for each gene and cell type, you can compare HD and control using:

| Metric                        | Information captured                             |
| ----------------------------- | ------------------------------------------------ |
| Wasserstein distance          | Magnitude of spatial redistribution              |
| Hellinger distance            | Difference in normalized spatial distributions   |
| Jensen–Shannon divergence     | Overall distributional dissimilarity             |
| Difference in median distance | Direction of transcript redistribution           |
| Nuclear enrichment score      | Preferential nuclear or cytoplasmic localization |
| Ripley's K function           | Subcellular transcript clustering                |

Given your recent interest in the Hellinger transformation, you could also construct normalized radial histograms and use Hellinger distance to compare transcript distributions. However, Wasserstein distance may be more interpretable because it accounts for the physical ordering of spatial bins.

### **C. Separate gene expression changes from localization changes**

I think this could become one of the central contributions of the study.

Conceptual classification of genes based on differential expression and differential subcellular localization.

The upper-left quadrant is particularly interesting: genes that exhibit substantial redistribution without substantial changes in overall expression.

These changes would be largely missed by conventional single-cell transcriptomic analysis. Single-nucleus RNA-seq might register them as expression changes without being able to distinguish redistribution from changes in total cellular expression.

## **5. Application to the recently published human HD MERFISH dataset**

The dataset from the 2026 Cell paper, [Multimodal spatial transcriptomics redefines cortical pathology in Huntington’s disease](https://www.sciencedirect.com/science/article/pii/S0092867426012109?utm_source=chatgpt.com), is particularly attractive for your proposed study.

It includes several measurements that could be associated with subcellular transcript distribution:

MM-1128 dataset

# **185,721**

Cells · 1,128 genes

4 control and 5 HD cortices

MM-188 dataset

# **428,973**

Cells · 188 genes

6 control and 8 HD cortices

The associated measurements include somatic CAG repeat estimates, huntingtin inclusion characteristics, nuclear and cell volumes, DNA damage markers and chromatin-associated measurements.&#x20;

[image](https://www.google.com/s2/favicons?domain=https://www.sciencedirect.com\&sz=32)

ScienceDirect+1



Rather than simply comparing HD and control, you could investigate the relationship between transcript localization and pathological burden within individual HD neurons.

#### **Hypothetical relationship with somatic CAG expansion**

Hypothetical relationship, not actual experimental data.

You could test whether transcript redistribution is:

- Associated with somatic CAG repeat expansion.
- Associated with nuclear huntingtin inclusions.
- Detectable in HD neurons without detectable inclusions.
- Greater in vulnerable neuronal subtypes.
- Associated with DNA damage or epigenetic alterations.
- Present in glial populations despite differences in neuronal and glial pathology.

This would be considerably more informative than a simple case-control comparison.

### **Important data availability issue**

I checked the [Dryad data repository](https://doi.org/10.5061/dryad.fj6q57485?utm_source=chatgpt.com) for this paper. The deposited files contain processed AnnData objects, expression matrices and cell-level spatial coordinates.

However, individual transcript coordinates and nuclear segmentation masks are not listed among the deposited files.

For your proposed analysis, you would need to obtain:

- Individual transcript XYZ coordinates and gene identities.
- Cell assignments for each transcript.
- Nuclear and soma segmentation masks.
- Matching cell identifiers linking transcripts to pathological metadata.
- Ideally, raw or processed fluorescence images for validation.

You may need to contact the authors to obtain these data. This is currently the main feasibility limitation I identified.

## **6. Statistical analysis**

One of the most important considerations is separating genuine disease-associated redistribution from morphological and technical changes.

I would model nuclear transcript counts using a beta-binomial mixed-effects model:

\\[ N\_{ig}^{nuc}\sim \operatorname{BetaBinomial}(N\_{ig}^{total},p\_{ig},\phi_g) \\]

\\[ \begin{aligned} \operatorname{logit}(p\_{ig})={}&\beta_0+ \beta_1 HD_i\\\ &+\beta_2\log(V_i^{nuc}/V_i^{cyto})\\\ &+\beta_3 Batch_i+u\_{donor} \end{aligned} \\]

Here, the disease coefficient \\(\beta_1\\) represents a change in nuclear localization after accounting for nuclear-to-cytoplasmic volume ratios and experimental batch.

You could then replace disease status with CAG repeat measurements to assess the association with pathological burden within HD donors.

The critical confounding factors are:

| Confounding factor                 | Recommended control                                             |
| ---------------------------------- | --------------------------------------------------------------- |
| Neuronal soma shrinkage            | Normalize by cellular geometry                                  |
| Nuclear size changes               | Account for nuclear-to-cytoplasmic volume ratio                 |
| Low transcript counts              | Count-based models and gene filtering                           |
| Segmentation errors                | Validate with nuclear and soma images                           |
| Tissue sectioning                  | Control for truncated cells and nuclei                          |
| Donor variability                  | Donor-level inference and replication                           |
| Cell-state composition             | Compare within matched neuronal or glial subtypes               |
| Extrasomatic detection limitations | Restrict primary conclusions to reliably segmented compartments |
| Multiple testing                   | FDR correction across genes and cell types                      |

Despite having hundreds of thousands of cells, the number of independent human donors remains relatively small. I would therefore validate mixed-model results using donor-level summaries and leave-one-donor-out sensitivity analysis.

## **7. How I would structure the research project**

## **1**

**Establish a reference atlas of subcellular RNA localization**

Characterize gene-specific localization patterns across healthy neuronal and glial populations.

## **2**

**Identify disease-associated transcript redistribution**

Compare the same genes within matched cell types between HD and control donors.

## **3**

**Associate RNA localization with pathological burden**

Relate redistribution to CAG repeat expansion, huntingtin aggregation and cellular morphology.

## **4**

**Develop subcellular biomarkers of neuronal vulnerability**

Test whether RNA localization features provide predictive information beyond conventional gene expression and cellular morphology, using held-out donors.

## **8. Potential novelty and research significance**

I would rate this as a promising research direction, especially if you expand the investigation beyond HTT.

| Aspect                                           | Assessment                           |
| ------------------------------------------------ | ------------------------------------ |
| Biological rationale                             | Very strong                          |
| Novelty of investigating HTT alone               | Limited by previous studies          |
| Systematic analysis across hundreds of genes     | Potentially high novelty             |
| Investigation of glial RNA redistribution        | Particularly interesting             |
| Association with single-cell pathological burden | High potential                       |
| Compatibility with your existing expertise       | Very high                            |
| Technical feasibility                            | Conditional on raw data availability |

A potential research title would be:

**Subcellular transcriptome reorganization reveals cell-type-specific vulnerability in Huntington’s disease**

Or, with a stronger methodological emphasis:

**Single-molecule spatial transcriptomics reveals disease-associated remodeling of subcellular RNA organization in Huntington’s disease**

My recommendation is to initially focus on **nuclear versus cytoplasmic transcript redistribution**, rather than dendritic or axonal redistribution, because of the limitations of MERFISH transcript detection and assignment outside the soma.

Ultimately, the most compelling finding would be the identification of a set of genes whose subcellular localization systematically changes with pathological burden despite relatively stable total cellular expression.

That would establish subcellular RNA organization as an additional dimension of molecular pathology, complementary to gene expression, cellular morphology and tissue-level spatial organization. It could also provide a generalizable framework that you could subsequently apply to your Alzheimer's disease MERFISH dataset.&#x20;