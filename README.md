# Donor-matched fresh and cultured nasal epithelial samples, reveal gene pathways associated with response to Elexacaftor/Tezacaftor/Ivacaftor


This repository contains the R scripts, Python scripts and Jupyter notebooks used for:

- **single-cell RNA-seq** of 26 human nasal epithelial cultures (CF-F508del/F508del, CF-W1282X and non-CF donors);
- **bulk RNA-seq** of nasal cultures from 34 F508del/F508del donors and non-CF donors, differentiated for 14 or 28 days at air–liquid interface;
- **bulk RNA-seq** of fresh (uncultured) nasal brushings from CF donors;
- **partial least squares (PLS) regression** relating bulk RNA-seq of fresh brushings and day-28 cultures to the Ussing chamber response and the clinical FEV1 response to ETI.

## Data availability

Raw and processed sequencing data are available from [repository and accession numbers to be added].

The input files of the PLS analysis (`pls/`) are not part of this repository: the TPM tables of the fresh brushings and day-28 cultures, the gene lists used for filtering, and the Ussing chamber and FEV1 responses per donor are available from [location to be added]. The header of `pls/15_pls_transcriptomic_score_vs_response.py` describes each file.

## Repository structure

```
single_cell/            scRNA-seq analyses (Seurat, MAST, Dirichlet regression, module scores)
single_cell/STREAM_notebooks/   pseudotime trajectory analysis (STREAM, Python)
bulk/                   bulk RNA-seq analyses (DESeq2, fgsea, CIBERSORTx deconvolution, module scores)
figures/                re-plots of imaging- and infection-related data
pls/                    PLS regression of bulk RNA-seq on ETI response (Python)
```

Scripts are numbered in the order in which they depend on each other. Each script starts with a header describing what it produces, its inputs and its outputs.

## Requirements

**R** (analyses were run with R 4.x; Seurat v3.1):
Seurat, MAST, DESeq2, fgsea, DirichletReg, vegan, compositions, Tjazi (GitHub: thomazbastiaanssen/Tjazi), overlapping, clusterProfiler, ReactomePA, DOSE, topGO, gage, biomaRt, org.Hs.eg.db, org.Mm.eg.db, GO.db, KEGG.db, genefilter, FactoMineR, ggplot2, ggpubr, ggridges, ggrepel, ggsci, ggtext, ggpp, ggfortify, cowplot, ComplexHeatmap, circlize, pheatmap, RColorBrewer, wesanderson, BacArena (colour palette only), igraph, network, sna, ndtv, RCy3, dplyr, tidyr, tidyverse, reshape2, data.table, readxl, stringr, forcats, scales, Matrix.

**Python** 3.7 with **STREAM** v1.1 (single-cell trajectory reconstruction).

**Python** 3.10 for the PLS analysis (`pls/`): numpy, pandas, scipy, scikit-learn, openpyxl, matplotlib, seaborn; the versions used are pinned in `pls/requirements.txt`.

**Other tools:** CIBERSORTx (web portal, https://cibersortx.stanford.edu) for deconvolution of bulk RNA-seq; Cytoscape (with RCy3) for the cell-type correlation network.

**Upstream processing (not included):** scRNA-seq reads were processed with Cell Ranger (10x Genomics). Bulk RNA-seq reads were processed with FastQC, Trim Galore, STAR 2.7.1a (hg38), samtools and featureCounts. The scripts here start from the Cell Ranger filtered matrices and the featureCounts tables.

## Setup

Each script has a `PATHS` block at the top:

```r
PROJECT_DIR <- "."   # project folder on the local computer
CLUSTER_DIR <- "."   # project folder on the compute cluster
```

Set these to the folder that holds the input data. Steps marked "Niagara" in the script headers were run on an HPC cluster (SciNet Niagara); all other steps were run locally. Input files are listed in each script header.

Some steps appear as commented-out code. They were run once interactively, and they are kept so that every step of the analysis is documented.

## Workflow

### Single-cell RNA-seq

| Script | Analysis | Main outputs |
|---|---|---|
| `01_sc_integration_clustering_celltypes_CFTR.R` | QC, SCTransform normalisation, reference-based integration of 26 samples, clustering and cell-type annotation; cell-type proportions per genotype (Dirichlet regression); CFTR expression by cell type and genotype; marker-gene violin plots; Spearman correlations between cell types; CIBERSORTx signature matrix; input files for STREAM | UMAPs, marker violin plots, cell-type abundance plots, CFTR plots and tests, correlation table for the cell-type network, signature matrix |
| `STREAM_notebooks/01b_STREAM_trajectory_*.ipynb` | Pseudotime trajectories for non-CF, CF-F508del and CF-W1282X cultures | STREAM plots |
| `02_sc_DE_MAST_responders_vs_nonresponders.R` | Differential expression (MAST) between cultures with strong and poor in-vitro responses to elexacaftor/tezacaftor/ivacaftor (ETI), across all cells and within each cell type | DEG tables |
| `03_sc_dirichlet_celltype_proportions_responders_vs_nonresponders.R` | Cell-type proportions in strong vs poor responders (Dirichlet regression) | bar plots, p-value tables |
| `04_sc_CFTR_expression_by_celltype_and_common_DEG_signatures.R` | Fraction of cells expressing CFTR and each cell type's share of total CFTR expression; genes consistently up/down-regulated in responders for both functional read-outs | CFTR expression plots, gene signature lists |
| `05_sc_module_scores_common_DEG_signatures_UMAP.R` | Module scores of the responder gene signatures | UMAPs of signature scores |
| `12_sc_module_scores_bulk_pathways_and_top4_risk_genes.R` | Per-cell module scores of bulk-derived pathway gene sets and of the 4-gene risk module (FN1, LCN2, C3, OLFM4) | score tables |
| `13_sc_ridge_plots_module_scores_and_distribution_overlap.R` | Score distributions per cell type in strong vs poor responders and their overlap | ridge plots, overlap bar plots |

### Bulk RNA-seq

| Script | Analysis | Main outputs |
|---|---|---|
| `06_bulk_counts_metadata_CIBERSORTx_fractions_dirichlet.R` | Count matrix and sample metadata; CIBERSORTx-predicted cell-type fractions ordered by functional response; Dirichlet regression of predicted fractions (strong vs poor responders) | count matrix, predicted-fraction plots, p-value tables |
| `06b_bulk_CIBERSORTx_composition_day14_vs_day28.R` | Predicted cell-type composition at day 14 vs day 28 (paired Wilcoxon tests on CLR-transformed fractions, PERMANOVA, dispersion test) | test results |
| `07_bulk_DESeq2_fgsea_top10_responders_vs_nonresponders.R` | DESeq2 of the 10 strongest vs 10 poorest responders (day 28 and day 14; two functional read-outs); 30-gene risk module; Reactome enrichment (fgsea) | DEG tables, risk-module gene list, enrichment tables |
| `08_bulk_fgsea_pathway_subset_and_module_score_correlations.R` | Reactome enrichment ranked by sign(log2FC)·−log10(p); pathway module scores and their correlation with functional response | pathway dot plots, correlation tables |
| `09_bulk_DESeq2_CF_vs_nonCF_and_volcano_plots.R` | DESeq2 of CF vs non-CF cultures; volcano plots for CF vs non-CF and for strong vs poor responders | volcano plots, DEG tables |
| `10_bulk_risk_module_scores_top30_top4_genes.R` | 30-gene and 4-gene risk module scores per donor and their correlation with functional response | score tables, scatter plots |
| `11_bulk_modifier_genes_risk_module_infection_cell_composition.R` | CF modifier genes among responder DEGs (bulk and single-cell); predicted composition ordered by risk score; composition and risk score by chronic *Pseudomonas aeruginosa* infection (PERMANOVA, dispersion test, Dirichlet regression) | dot plots, bar plots, test results |

### PLS regression on ETI response (Python)

| Script | Analysis | Main outputs |
|---|---|---|
| `pls/15_pls_transcriptomic_score_vs_response.py` | One-component PLS regression of log2(TPM+1) expression (2,000 most variable genes, z-scored) on the response to ETI, for fresh brushings vs Ussing chamber FSK response, day-28 cultures vs Ussing chamber FSK response, and fresh brushings vs relative FEV1 change; donor-specific PLS scores, gene contributions, correlation with the response | gene contribution tables, score tables, summary statistics |
| `pls/16_pls_plot_scores.py` | Donor-specific PLS score vs response, with regression line and 95% confidence interval | scatter plots |

To run them, install the packages and run the two scripts in order. `DATA_DIR` is the folder that holds the six input files (TPM tables, gene lists, Ussing chamber and FEV1 responses; listed in the header of script 15), all at the same level. `OUTPUT_DIR` receives the tables and the figures.

```bash
pip install -r pls/requirements.txt
python pls/15_pls_transcriptomic_score_vs_response.py DATA_DIR OUTPUT_DIR
python pls/16_pls_plot_scores.py OUTPUT_DIR
```

### Other

| Script | Analysis |
|---|---|
| `figures/14_replot_cell_number_vs_response_and_risk_score_by_infection.R` | Cell number from automated image analysis vs functional response (Spearman correlation); risk module score by infection status |

Functional responses (Ussing chamber measurements), immunofluorescence, western blot and qPCR data were analysed separately and are described in the manuscript.

## Citation

If you use this code, please cite the manuscript [citation to be added].

## Contact

For questions, please contact the corresponding authors listed in the manuscript.
