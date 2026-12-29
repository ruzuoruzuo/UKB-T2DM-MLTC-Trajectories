# Distinct Multimorbidity Trajectories Following Type 2 Diabetes Diagnosis (UK Biobank)

Reproducible R analysis code for:

> **Distinct Multimorbidity Trajectories Following Type 2 Diabetes Diagnosis and Their Associations With Mortality: An Ambispective Study**

## Overview

This repository provides the complete statistical analysis pipeline used to construct post-diagnosis multiple long-term condition (MLTC) trajectories among individuals with type 2 diabetes mellitus (T2DM) in the UK Biobank (Application Number **95373**), evaluate their associations with all-cause mortality across logistic and time-dependent survival models, and investigate genetic susceptibility (UK Biobank Standard T2DM Polygenic Risk Score, Field **26285**) and 20 baseline physiological and inflammatory characteristics via LASSO generalized linear regression.

> **Data Governance Statement:** Individual-level UK Biobank data are restricted under the UK Biobank Material Transfer Agreement and are **not** included in this repository. Bona fide researchers may apply for access at [https://www.ukbiobank.ac.uk/](https://www.ukbiobank.ac.uk/).

## Pipeline Architecture

| Script | Description | Primary Output |
| :-- | :-- | :-- |
| `R/00_config.R` | Centralized relative directory paths and expected input CSV filenames | Path configuration |
| `R/01_cohort_prep_and_matching.R` | Cohort preparation, exclusions, propensity score estimation, and 1:8 exact birth-year matching | `data2_matched_217161.rds` |
| `R/02_table1_baseline_smd_matchedP.R` | Vectorized 1:8 matched cohort assembly and baseline table with absolute SMD & matched-stratum LRT P values | Table 1 |
| `R/03_mltc_cox_screening.R` | Multivariable Cox screening of 37 candidate MLTCs (IR >= 0.5/1,000 person-years, HR > 1, BH P_FDR < 0.05) | 20 candidate MLTCs; Supp Fig 2 |
| `R/04_disease_pairs_and_temporal_order.R` | Pairwise co-occurrence, RR, Phi-correlation (73 pairs), temporal order test, and 1:2 nested case-control `clogit` (26 core pairs) | Supp Fig 3; Supp Table 2; Figure 1 edges |
| `R/05_conditional_long_chains.R` | Conditional three- and four-disease chains within preceding-D0 subcohorts (19 tested; 10 significant) | Supp Table 3 |
| `R/06a_build_trajectory_classes.R` | Individual-level mapping of presence, count, and highest network layer (Class 1 n = 10,225 incl. PVD; Class 2 n = 22,199; Class 3 n = 23,418; joint-eligible n = 9,453) | `cases_fixed.rds` |
| `R/06b_trajectory_distributions_and_overlap.R` | Patient-level trajectory distributions and Venn overlaps across subgroups | Supp Figs 4–7 |
| `R/06c_overlap_table_and_examples.R` | Mutually exclusive 8-combination overlap table and 4 illustrative Class 1 patient mappings | Supp Table 10 |
| `R/07a_mortality_primary_fig2.R` | All-cause mortality logistic regression (presence, count with Class 1 >=5 grouped, highest layer) | Figure 2 |
| `R/07b_mortality_sensitivity_S6.R` | Mortality sensitivity analyses excluding death-registry diagnoses and time-dependent Cox models | Supp Table 6 |
| `R/08a_prs_and_lasso_models.R` | T2DM Standard PRS (Field 26285) associations with trajectory presence, count, and highest layer | Figure 3A |
| `R/08b_prs_discrete_and_interactions_S7_S8.R` | Discrete-outcome PRS models (robust Poisson, negative binomial, ordinal logistic) & formal `PRS x factor` interaction tests | Supp Tables 7–8 |
| `R/09_lasso_2b_fig3_supp4_supp8.R` | Logistic & Gaussian LASSO GLM (34 dummy-coded terms; 10-fold CV `lambda.min`), dual-colorbar 20-biomarker heatmap, and CV fitting curves | Figure 3; Supp Table 4; Supp Fig 8 |
| `R/10_first_occurrences_sources_S5.R` | UK Biobank First Occurrences multi-source ascertainment breakdown across 36 non-cancer MLTCs | Supp Table 5 |
| `R/11_26pairs_robustness_validation_S9.R` | Two-sided exact binomial test, full-cohort time-dependent Cox (retaining reverse-order patients), and 500-iteration bootstrap for all 26 core pairs | Supp Table 9 |

## Software Requirements

- **R** >= 4.4.3
- Core CRAN packages: `data.table`, `dplyr`, `tidyr`, `lubridate`, `survival`, `lme4`, `MASS`, `sandwich`, `lmtest`, `glmnet`, `ggplot2`, `ggdendro`, `patchwork`, `gridExtra`, `forestploter`, `VennDiagram`, `openxlsx`

## Usage

1. Place your authorized UK Biobank extracted CSV files inside `data_raw/` matching the filenames defined in `R/00_config.R` (or set `UKB_RAW_DIR` and `UKB_OUT_DIR` environment variables).
2. Run the numbered scripts sequentially from the repository root (`Rscript R/02_table1_baseline_smd_matchedP.R`, etc.).

## License

This code is released under the MIT License (see [LICENSE](LICENSE)).
