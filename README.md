# Single-cell RNA-seq analysis of ADAR1-deficient melanoma

## Aims

The primary aim of this project is to gain hands-on experience in single-cell RNA sequencing (scRNA-seq) data analysis using R, while developing a reproducible bioinformatics workflow and learning to interpret transcriptomic data in a biological context.

The biological objectives are to identify immune cell populations in the tumour microenvironment, compare their relative abundance between ADAR1-knockout and control tumours, and investigate condition-associated changes in gene expression and biological pathways.

## Biological background: What is ADAR1?

ADAR1 (adenosine deaminase acting on RNA 1) is an RNA-editing enzyme that converts adenosine (A) to inosine (I) in double-stranded RNA, helping prevent the innate immune system from mistaking endogenous RNA for viral RNA. In melanoma, loss of ADAR1 can activate RNA-sensing pathways involving MDA5 and PKR, promoting tumour inflammation and growth inhibition and increasing sensitivity to immune checkpoint blockade ([Ishizuka et al., 2019](https://doi.org/10.1038/s41586-018-0768-9)). This provides the biological rationale for investigating changes in immune cell composition and transcriptional states; the knockout is in the tumour cells, not the immune cells being analysed.

## Dataset

- **Source:** [NCBI GEO — GSE110746](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE110746).
- **Study:** Murine B16 melanoma, profiled using 10x Genomics scRNA-seq, with two ADAR1-knockout samples (`ADAR_S1`, `ADAR_S2`) and two controls (`Control_S3`, `Control_S4`).
- **Input:** Published gene-by-cell count matrix (27,998 genes × 8,838 cell barcodes); read alignment and quantification were not repeated.
- **Reference:** Ishizuka et al. (2019), *Loss of ADAR1 in tumours overcomes resistance to immune checkpoint blockade*, Nature 565, 43–48. [DOI](https://doi.org/10.1038/s41586-018-0768-9).

## Analysis workflow

```mermaid
flowchart TD
    subgraph PRE["1. Data preparation"]
        A["00 — R environment setup"] --> B["01 — Load 10x count matrix"]
        B --> C["02 — Quality control"]
        C --> D["02b — Doublet detection and final filtering"]
        D --> E["03 — Normalization and feature selection"]
    end
    subgraph ANN["2. Cell population identification"]
        F["04 — Scaling and PCA"] --> G["05 — Clustering and UMAP"]
        G --> H["06 — Marker gene identification"]
        H --> I["07 — Cell type annotation"]
        I --> J["07b — Published marker validation"]
        J --> K["07c — Immune reclustering and sensitivity assessment"]
    end
    subgraph BIO["3. Biological comparisons"]
        L["08 — Immune cell composition"]
        M["09 — Pseudobulk differential expression (edgeR)"]
    end
    subgraph FUNC["4. Functional interpretation"]
        N["GO over-representation analysis"]
        O["Gene Set Enrichment Analysis (GSEA)"]
        P["Biological interpretation and final report"]
        N --> P
        O --> P
    end
    E --> F
    K --> L
    K --> M
    M --> N
    M --> O
    L --> P

    classDef done fill:#dceee4,stroke:#367653,color:#173d29;
    classDef active fill:#fff0cd,stroke:#a36c13,color:#503500;
    classDef pending fill:#eef0f3,stroke:#858b95,color:#343a45,stroke-dasharray: 4 3;
    class A,B,C,D,E,F,G,H,I,J,K,L done;
    class M active;
    class N,O,P pending;
```

**Status:** Green — completed; amber — in progress; grey — planned.

| Step | Purpose and approach |
| --- | --- |
| 00 — Setup | Configure the R environment, dependencies, output directories and random seed for reproducibility. |
| 01 — Data loading | Import the 10x count matrix into Seurat and assign sample and experimental-condition metadata. |
| 02 — Quality control | Assess UMI counts, detected genes and mitochondrial expression to identify low-quality cells. |
| 02b — Doublet detection | Identify potential multiplets with scDblFinder per sample and retain predicted singlets with >200 detected genes and <15% mitochondrial counts (8,340 cells). |
| 03 — Normalization and feature selection | Apply log-normalization and identify 2,000 highly variable genes to capture informative expression differences. |
| 04 — Scaling and PCA | Scale variable genes and calculate 50 principal components to reduce dimensionality and summarize transcriptional variation. |
| 05 — Clustering and UMAP | Construct a nearest-neighbour graph, compare Louvain and Leiden clustering (20 PCs, resolution 0.5), and visualize cell populations using UMAP. |
| 06 — Marker identification | Identify cluster-enriched genes using the Wilcoxon rank-sum test to characterize transcriptionally distinct populations. |
| 07 — Cell type annotation | Assign cell identities using canonical markers and cross-check them against SingleR reference predictions. |
| 07b — Published marker validation | Compare annotations with marker signatures reported in the original publication to assess biological concordance. |
| 07c — Immune-specific reclustering | Exclude melanoma cells and fibroblasts, recalculate variable genes and PCA, refine immune identities and assess clustering sensitivity across resolutions and PC selections (14 populations; 7,030 cells; 30 PCs; Leiden resolution 0.9). |
| 08 — Cell composition | Calculate immune population proportions per sample and compare equally weighted condition means to assess relative abundance differences. |
| 09 — Differential expression (in progress) | Aggregate raw counts by cell type and sample, then use edgeR to investigate condition-associated expression differences while respecting biological replication. |

## Current findings and limitations

- Combined cytotoxic and proliferating CD8+ T cells accounted for an average of 23.13% of immune cells in knockout samples versus 14.65% in controls.
- Inflammatory monocytes were relatively more abundant and resident-like macrophages less abundant in both knockout samples than in either control.
- The analysis is exploratory: two biological replicates per condition limit statistical power, relative abundance does not establish absolute infiltration, and marker-based identities remain provisional.
- No computational batch correction was applied; melanoma cells were excluded from immune composition because of their non-immune identity and potential spike-in origin, which was not verified at the barcode level.

## Reproducibility

**Environment:** R 4.4.1 / Bioconductor 3.20; main packages: Seurat, scDblFinder, SingleCellExperiment, SingleR, celldex, BiocParallel, edgeR, dplyr, tidyr and ggplot2.

Place the extracted 10x matrix, gene and barcode files in `data/`, open the R project, and run the numbered scripts in `scripts/` sequentially from the project root (seed: 1234).

Intermediate Seurat objects are stored in `checkpoints/`, tables in `results/tables/`, and figures in `results/figures/`; the refined immune object is `checkpoints/07c_immune_annotated_seurat.rds`.

## Next steps

1. Complete pseudobulk differential expression with edgeR: assess dispersion, fit quasi-likelihood models, apply false discovery rate correction and visualize results (cytotoxic CD8+ T-cell aggregation, gene filtering, TMM normalization and MDS are complete).
2. Extend differential expression to other selected immune populations.
3. Perform Gene Ontology over-representation analysis using tested genes as the background to identify enriched biological processes.
4. Perform Gene Set Enrichment Analysis (GSEA) on ranked gene lists to identify coordinated pathway changes.
5. Interpret findings in the context of the original study, finalize the report and document package versions and dependencies for reproducibility.
