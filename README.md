# TCGA-LIHC & GTEx ITIH4 Splicing Analysis Pipeline

This repository contains an R-based bioinformatic pipeline to analyze alternative splicing events of **ITIH4** (specifically the exon 15/16 skip isoform, ITIH4-202) across hepatocellular carcinoma (TCGA-LIHC) and healthy tissues (GTEx). The workflow processes RNA-Seq bulk expression data and evaluates splice junction frequencies utilizing `recount3` and ENCODE eCLIP data.

## Repository Structure

```text
.
├── itih4_v202.Rproj
├── .gitignore                # Excludes large data caches and local history
├── README.md                 # Project documentation
├── scripts/                  # Sequential analysis scripts (11 to 18)
│   ├── LIHC_11_itih4_quickcheck.R
│   ├── LIHC_12_itih4_junction_analysis.R
│   └── ...
├── DGE_GSEA/                 # Output directory for tables and CSVs (auto-generated)
├── plots/                    # Output directory for generated figures (auto-generated)
└── data/                     # Data cache (auto-generated)
