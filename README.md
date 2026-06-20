# Strategy A pipeline: keep scTenifoldKnk as main Figure 3

This pipeline follows the revised Strategy A figure logic:

- Figure 1: GSE228597 tissue scRNA-seq identifies MNP_IL1B_high
- Figure 2: Functional characterization of MNP_IL1B_high
- Figure 3: Exploratory TMEM173 virtual knockout using scTenifoldKnk
- Figure 4: CellChat-inferred communication from TMEM173-detectable myeloid cells to T/NK cells
- Figure 5: Cross-context myocarditis validation across murine and human datasets
- Figure 6: IMvigor210 immunotherapy response, cytotoxicity, survival, and Cox analysis

## Required local input files

Put files under `data/`, or edit `config/config.R`.

```text
data/
├── GSE228597_combined_tissue_data.h5ad
├── GSE227437_RAW/
│   ├── GSM7100375_M_JC-L1-L1_barcodes.tsv.gz
│   ├── GSM7100375_M_JC-L1-L1_features.tsv.gz
│   ├── GSM7100375_M_JC-L1-L1_matrix.mtx.gz
│   └── ...
└── IMvigor210CoreBiologies_1.0.0.tar.gz
```

GSE35182 and GSE4172 are downloaded automatically via GEOquery.

## Run order

```r
source("scripts/00_setup_and_versions.R")
source("scripts/01_Figure1_GSE228597_discovery.R")
source("scripts/02_Figure2_functional_characterization.R")
source("scripts/03_Figure3_scTenifold_TMEM173.R")
source("scripts/04_Figure4_CellChat_TMEM173.R")
source("scripts/05_Figure5_cross_context_validation.R")
source("scripts/06_Figure6_IMvigor210_outcomes.R")
source("scripts/07_make_supplementary_tables.R")
```

Outputs are written to `figures/`, `tables/`, `objects/`, `results/`, and `logs/`.

## Manuscript wording

Use:
- "exploratory TMEM173 virtual knockout"
- "STING-associated" or "TMEM173-detectable"
- "CellChat-inferred communication"
- "hypothesis-generating"

Avoid:
- "STING proves causality"
- "STING1 KO confirms preserved killing"
- "STING drives ICI-myocarditis"
