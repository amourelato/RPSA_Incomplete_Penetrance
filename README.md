# Code for the paper: A mechanism of incomplete penetrance for human disorders dominant by haploinsufficiency

This repository contains code for the analyses performed for the study "A mechanism of incomplete penetrance for human disorders dominant by haploinsufficiency":

## Repository Structure

```
.
├── data/
│   ├── BMPR2_IBD_Plotting_Aux_Files/        # Auxiliary files for PAH-BMPR2 IBD plotting
│   ├── BMPR2_IBIS_Outputs/                  # IBIS IBD detection outputs for PAH-BMPR2 cohort
│   ├── Genetic_Maps/                        # Genetic maps for chr2 and chr3
│   ├── GTEx_RPSA_eQTL/
│   │   ├── GTEx_Analysis_v8_eQTL_covariates/  # GTEx eQTL covariates
│   │   ├── GTEx_PLINK_files_for_RPSA/         # Private — not uploaded (request via dbGaP)
│   │   └── RPSA_Expression/                   # RPSA expression data
│   ├── Individual_Blocks_Group_Phenotype/   # Phenotype and block files for bootstrap analyses
│   ├── PARM_Model_Inputs/                   # Pre-trained PARM models
│   ├── RPSA_IBD_Plotting_Aux_Files/         # Auxiliary files for ICA-RPSA IBD plotting
│   ├── RPSA_IBIS_HapIBD_Outputs/            # IBIS and HapIBD outputs for ICA-RPSA cohort
│   ├── RPSA_WT_Grouping_Files/
│   │   ├── ColocBoost_CoS/                    # colocBoost results
│   │   ├── Multiplex_Structure_and_Denovo_Haplotype_Assignment/  # Family structure helpers
│   │   └── SHAPEIT5_Phased/                   # Private — not uploaded
│   └── Sibling_IBS_Files/
│       ├── GnomAD_v3_chr3_MAF/                # Not uploaded — file too large
│       └── unphased_Chr3_VCF/                 # Private — not uploaded
├── results/
│   ├── AlphaGenome_ISM_Output/                     # AlphaGenome ISM results for RPSA promoter
│   ├── Block_Bootstrap_Outputs/                    # Block bootstrap chi-squared and odds ratio CIs
│   ├── BMPR2_IBIS_Plotting_Output/                 # IBD plots for PAH-BMPR2 cohort
│   ├── colocBoost_Outputs/                         # Multi-tissue eQTL colocalization results
│   ├── Genetic_Maps_IBIS/                          # Genetic maps with recombination rates added
│   ├── PARM_ISM_Output/                            # PARM ISM results and plots for RPSA promoter
│   ├── RPSA_IBIS_HapIBD_Plotting_Together_Output/  # IBD plots for ICA-RPSA cohort
│   ├── RPSA_WT_Grouping_Outputs/                   # WT allele groupings for ICA-RPSA cohort
│   └── Sibling_IBS_Outputs/                        # Sibling IBS region results
└── scripts/
    ├── Block_Bootstrap/           # Bootstrap resampling analyses
    ├── Grouping_WT_RPSA/          # Groups ICA-RPSA cohort individuals by WT allele sequence
    ├── IBD_Work/                  # Identity by descent analyses
    ├── ICA_AX_AS_IBS_Analysis/    # IBS analyses (requires private data to generate results)
    ├── RPSA_eQTL_colocBoost/      # eQTL colocalization analysis (requires private data to generate results)
    ├── RPSA_promoter_ISM/         # In-silico mutagenesis analyses
    └── Sibship_Analysis/          # Sibship likelihood analyses
```

> **Note on private data:** Some scripts require access to private genotype data from the GTEx consortium and/or genotype data generated in this study in that cannot be shared publicly. These scripts are clearly marked below. Their outputs are already present in the `results/` directory so that all downstream analyses and figures can still be reproduced. To obtain private genotype data generated in this study, please contact the corresponding authors (amourelato@rockefeller.edu; casanova@rockefeller.edu; bebo283@rockefeller.edu). To obtain private genotype data from the GTEx consortium, please submit a request through dbGaP (https://www.gtexportal.org/home/protectedDataAccess). The protected data used for the analyses described in this manuscript were obtained from dbGaP under accession number
phs000424v.8.p2 on 04/23/2024.

## Requirements

### Python

Python version: **3.11.9**

The following packages are required. Depending on the script, different conda environments may be needed (see individual script sections below for details).

| Package | Version |
|---|---|
| numpy | 2.4.0 |
| pandas | 2.3.3 |
| scipy | 1.17.0 |
| matplotlib | 3.10.8 |
| seaborn | 0.13.1 |
| logomaker | 0.8.6 |
| alphagenome | 0.5.1 |

### R

R version: **4.3.3**

| Package | Version |
|---|---|
| Matrix | 1.6-5 |
| colocboost | 1.0.4 |
| dplyr | 1.1.4 |
| tidyr | 1.3.1 |
| scales | 1.3.0 |
| stringr | 1.5.1 |
| ggplot2 | 3.5.2 |
| here | 1.0.1 |

### Special conda environment: `parm_env`

One script (`Run_PARM_ISM_RPSA_Promoter.sh`) requires a dedicated conda environment named **exactly** `parm_env`. Create it with:

```bash
conda create -n parm_env -c conda-forge -c bioconda -c pytorch parm
```

## Getting Started

Clone the repository:

```bash
git clone https://github.com/amourelato/RPSA_Incomplete_Penetrance.git
```

Once the repository is cloned, and the required packages are installed, all scripts (except those requiring private data — see notes below) can be run directly and will place their outputs in the appropriate subdirectory of `results/`.

## Scripts

### Block_Bootstrap

Block bootstrap resampling analyses to assess the significance of associations between predicted expression and disease.

- **`Block_Bootstrap_Resampling_5UTR.py`** — Performs block bootstrap resampling to calculate a 95% confidence interval of a chi-squared test statistic for 5'UTR variants.
- **`Block_Bootstrap_Resampling_Coding.py`** — Performs block bootstrap resampling to calculate a 95% confidence interval of a chi-squared test statistic for coding variants.
- **`Block_Bootstrap_Resampling_Odds_Ratio_5UTR.py`** — Calculates a 95% confidence interval of an odds ratio for 5'UTR variants using block bootstrap resampling.
- **`Block_Bootstrap_Resampling_Odds_Ratio_Coding.py`** — Calculates a 95% confidence interval of an odds ratio for coding variants using block bootstrap resampling.

Run from the `scripts/Block_Bootstrap/` directory:

```bash
python Block_Bootstrap_Resampling_5UTR.py
python Block_Bootstrap_Resampling_Coding.py
python Block_Bootstrap_Resampling_Odds_Ratio_5UTR.py
python Block_Bootstrap_Resampling_Odds_Ratio_Coding.py
```

---

### IBD_Work

Identity by descent analyses for chromosomes 2 and 3.

- **`chr2_calculate_rate_reorder_genetic_map.sh`** — Adds a recombination rate to a genetic map of chromosome 2. Uses only `awk`; no special dependencies required.
- **`chr3_calculate_rate_reorder_genetic_map.sh`** — Adds a recombination rate to a genetic map of chromosome 3. Uses only `awk`; no special dependencies required.
- **`plot_ibd_pairs_BMPR2.py`** — Plots IBD regions on chromosome 2 (BMPR2) for siblings in the PAH-BMPR2 cohort.
- **`plot_ibd_pairs_RPSA.py`** — Plots IBD regions on chromosome 3 (RPSA) for siblings in the ICA-RPSA cohort.

Run from the `scripts/IBD_Work/` directory:

```bash
bash chr2_calculate_rate_reorder_genetic_map.sh
bash chr3_calculate_rate_reorder_genetic_map.sh
python plot_ibd_pairs_BMPR2.py
python plot_ibd_pairs_RPSA.py
```

---

### ICA_AX_AS_IBS_Analysis

> **Requires private data** These scripts depend on private cohort-level genotyping data (VCF files) that cannot be shared publicly, as well as a chromosome 3 MAF file from gnomAD that exceeds GitHub's file size limits. The outputs of these scripts are already saved in `results/` and can be used directly by downstream analyses.

- **`ICA_AS_Sibling_Discordant.py`** — Takes a VCF file as input and calculates Identity by State (IBS) regions between the sibling pair in ICA-AS in the ICA-RPSA cohort.
- **`ICA_AX_Sibling_Discordant.py`** — Takes a VCF file as input and calculates Identity by State (IBS) regions between the sibling pair in ICA-AX in the ICA-RPSA cohort.

---

### RPSA_eQTL_colocBoost

> **Requires private data** This script depends on GTEx consortium genotype data (access-controlled), as well as RPSA expression files and covariate files that are publicly available but too large to host on GitHub. Links to obtain these files are provided in the manuscript. The outputs of this script are already saved in `results/`.

- **`Coloc_Boost_RPSA_eQTL_all_outputs_final.R`** — Performs multi-task colocalization on eQTLs of RPSA discovered across 13 different GTEx tissues with >400 donors in GTEx v8 using colocBoost.

---

### RPSA_promoter_ISM

In-silico mutagenesis analyses of the RPSA promoter region.

- **`RPSA_Promoter_AG_ISM_muti_tissue.py`** — Performs in-silico mutagenesis using Alphagenome on a region around the RPSA promoter.
- **`Run_PARM_ISM_RPSA_Promoter.sh`** — Performs in-silico mutagenesis using [PARM](https://github.com/vansteensellab/PARM) around the RPSA promoter. **Requires the `parm_env` conda environment (see Requirements above).**
- **`PARM_RPSA_Promoter_ISM_Plotting.py`** — Plots the output of the PARM ISM analysis.

Run from the `scripts/RPSA_promoter_ISM/` directory:

```bash
python RPSA_Promoter_AG_ISM_muti_tissue.py
bash Run_PARM_ISM_RPSA_Promoter.sh
python PARM_RPSA_Promoter_ISM_Plotting.py
```

---

### Grouping_WT_RPSA

> **Requires private data** This script depends on private genotype data that cannot be shared. Its output is already saved in `results/RPSA_WT_Grouping_Outputs/`.

- **`Group_WT_RPSA_at_CoS_Pos.py`** — Groups individuals in the ICA-RPSA cohort according to the sequence of their wild-type allele at specific colocalization positions.

---

### Sibship_Analysis

Sibship likelihood analyses testing whether inheritance of wild-type alleles is independent of disease phenotype.

- **`BMPR2_Sibship_Likelyhood.py`** — Tests the null hypothesis that inheritance of the wild-type allele of BMPR2 is independent of the disease phenotype in siblings in the PAH-BMPR2 cohort.
- **`RPSA_Sibship_Likelyhood.py`** — Tests the null hypothesis that inheritance of the wild-type allele of RPSA is independent of the disease phenotype in siblings in the ICA-RPSA cohort.

Run from the `scripts/Sibship_Analysis/` directory:

```bash
python BMPR2_Sibship_Likelyhood.py
python RPSA_Sibship_Likelyhood.py
```