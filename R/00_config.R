# ==============================================================================
# 00_config.R — Centralized Paths and Input File Definitions
# Study: Distinct Multimorbidity Trajectories Following Type 2 Diabetes Diagnosis
#        and Their Associations With Mortality: An Ambispective Study
# UK Biobank Application Number: 95373
# ==============================================================================

# Directory structure (override via environment variables if preferred)
RAW_DIR <- Sys.getenv("UKB_RAW_DIR", unset = "data_raw")
OUT_DIR <- Sys.getenv("UKB_OUT_DIR", unset = "output")

dir.create(file.path(OUT_DIR, "data"),   recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT_DIR, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT_DIR, "plots"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT_DIR, "qa"),     recursive = TRUE, showWarnings = FALSE)

# Expected UK Biobank extracted input CSVs (user-supplied under UKB MTA)
FILE_DIABETES_BASE  <- file.path(RAW_DIR, "ukb_baseline_diabetes.csv")
FILE_COMPLICATIONS  <- file.path(RAW_DIR, "ukb_complications_biomarkers.csv")
FILE_MULTIMORBIDITY <- file.path(RAW_DIR, "ukb_first_occurrences_40mltc.csv")
FILE_BIOAGE         <- file.path(RAW_DIR, "ukb_bioage_covars.csv")
FILE_SOCIODEMO      <- file.path(RAW_DIR, "ukb_sociodemographics.csv")
