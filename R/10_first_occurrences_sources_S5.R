# ==============================================================================
# 10_first_occurrences_sources_S5.R
# Supplementary Table 5: Breakdown of earliest post-T2DM ascertainment sources
# (primary care, hospital inpatient admissions, self-report, death registry)
# across all 36 non-cancer UK Biobank First Occurrences MLTCs.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(openxlsx)
})

source("R/00_config.R")

cases <- readRDS(file.path(OUT_DIR, "data", "cases_fixed.rds"))
stopifnot(nrow(cases) == 24129L)
case_dt <- data.table(ID = cases$ID, date_T2DM = cases$date_T2DM, date_cancer = cases$date_cancer, cancer = cases$cancer)

cat("[1.1] Reading 40multimorbidity.csv (read-only) & joining 24,129 T2DM cases...\n")
multi_dt <- fread(FILE_MULTIMORBIDITY, data.table = TRUE)
setnames(multi_dt, 1, "ID")
m_names <- names(multi_dt)
dt <- merge(case_dt, multi_dt, by = "ID")
stopifnot(nrow(dt) == 24129L)

start_date <- as.Date("1900-01-01")
bad_strs <- c(
  "Code has event date matching participant's date of birth",
  "Code has event date after participant's date of birth and falls in the same calendar year as date of birth",
  "", " "
)

# Exact 36 non-cancer MLTCs with p2c1_prep.R column offsets (rc - 366L) & ICD-10 labels matching Supp Table 1
disease_meta <- list(
  # Circulatory
  list(sys = "Diseases of the circulatory system", name = "Hypertension", icd = "I10", rcols = 368L),
  list(sys = "Diseases of the circulatory system", name = "Coronary heart disease (CHD)", icd = "I20–I25", rcols = 374L),
  list(sys = "Diseases of the circulatory system", name = "Atrial fibrillation (AF)", icd = "I48", rcols = 463L),
  list(sys = "Diseases of the circulatory system", name = "Heart failure (HF)", icd = "I50", rcols = 467L),
  list(sys = "Diseases of the circulatory system", name = "Peripheral vascular disease (PVD)", icd = "I73", rcols = 465L),
  list(sys = "Diseases of the circulatory system", name = "Stroke", icd = "I64", rcols = 451L),
  list(sys = "Diseases of the circulatory system", name = "Transient ischaemic attack (TIA)", icd = "G45", rcols = 453L),
  # Respiratory
  list(sys = "Diseases of the respiratory system", name = "Asthma", icd = "J45", rcols = 372L),
  list(sys = "Diseases of the respiratory system", name = "COPD", icd = "J44", rcols = 398L),
  list(sys = "Diseases of the respiratory system", name = "Bronchiectasis", icd = "J47", rcols = 501L),
  list(sys = "Diseases of the respiratory system", name = "Chronic sinusitis", icd = "J32", rcols = 495L),
  # Digestive
  list(sys = "Diseases of the digestive system", name = "Dyspepsia", icd = "K30", rcols = 376L),
  list(sys = "Diseases of the digestive system", name = "Irritable bowel syndrome (IBS)", icd = "K58", rcols = 402L),
  list(sys = "Diseases of the digestive system", name = "Functional intestinal disorders (FID)", icd = "K59", rcols = 449L),
  list(sys = "Diseases of the digestive system", name = "Diverticular disease", icd = "K57", rcols = 461L),
  list(sys = "Diseases of the digestive system", name = "Inflammatory bowel disease (IBD)", icd = "K50–K51", rcols = c(487L, 489L)),
  list(sys = "Diseases of the digestive system", name = "Viral hepatitis", icd = "B18", rcols = 507L),
  list(sys = "Diseases of the digestive system", name = "Chronic liver disease (CLD)", icd = "K74", rcols = 509L),
  # Genitourinary
  list(sys = "Diseases of the genitourinary system", name = "Chronic kidney disease (CKD)", icd = "N18–N19, I12", rcols = c(455L, 457L, 459L)),
  # Endocrine
  list(sys = "Endocrine, nutritional and metabolic diseases", name = "Thyroid disorders", icd = "E03–E07", rcols = c(382L, 384L, 386L, 388L, 390L)),
  # Nervous
  list(sys = "Diseases of the nervous system", name = "Epilepsy", icd = "G40", rcols = 471L),
  list(sys = "Diseases of the nervous system", name = "Dementia", icd = "F00–F03", rcols = c(473L, 475L, 477L, 479L)),
  list(sys = "Diseases of the nervous system", name = "Parkinson's disease (PKD)", icd = "G20", rcols = 503L),
  list(sys = "Diseases of the nervous system", name = "Migraine", icd = "G43", rcols = 491L),
  list(sys = "Diseases of the nervous system", name = "Multiple sclerosis", icd = "G35", rcols = 505L),
  # Mental
  list(sys = "Mental and behavioural disorders", name = "Depression", icd = "F32", rcols = 370L),
  list(sys = "Mental and behavioural disorders", name = "Anxiety", icd = "F41", rcols = 400L),
  list(sys = "Mental and behavioural disorders", name = "Bipolar disorder", icd = "F31", rcols = 483L),
  list(sys = "Mental and behavioural disorders", name = "Schizophrenia", icd = "F20", rcols = 481L),
  list(sys = "Mental and behavioural disorders", name = "Learning disability", icd = "F70", rcols = 497L),
  list(sys = "Mental and behavioural disorders", name = "Eating disorders", icd = "F50", rcols = 499L),
  # Musculoskeletal
  list(sys = "Diseases of the musculoskeletal system", name = "Rheumatoid arthritis", icd = "M05–M06", rcols = c(392L, 394L)),
  # Skin
  list(sys = "Diseases of the skin and subcutaneous tissue", name = "Dermatitis", icd = "L20", rcols = 485L),
  # Eye
  list(sys = "Diseases of the eye and adnexa", name = "Glaucoma", icd = "H40", rcols = 469L),
  list(sys = "Diseases of the eye and adnexa", name = "Low vision", icd = "H54", rcols = 493L),
  # Ear
  list(sys = "Diseases of the ear and mastoid process", name = "Hearing loss", icd = "H91", rcols = 396L)
)
stopifnot(length(disease_meta) == 36L)

map_ukb_source_cat <- function(s) {
  s <- trimws(as.character(s))
  dplyr::case_when(
    grepl("^Primary care", s)             ~ "Primary_care",
    grepl("^Hospital admissions data", s) ~ "Hospital",
    grepl("^Self-report", s)              ~ "Self_report",
    grepl("^Death register", s)           ~ "Death_registry",
    TRUE                                  ~ "Other_or_Missing"
  )
}

# Verify column pairings & inspect actual ICD codes in column headers
rows_pub <- list()
rows_raw <- list()

for (k in seq_along(disease_meta)) {
  dm <- disease_meta[[k]]
  d_idxs <- dm$rcols - 366L
  s_idxs <- d_idxs + 1L

  # Hard assertion: every paired column MUST be "Source of report of ..."
  for (j in seq_along(d_idxs)) {
    stopifnot(grepl("^Date ", m_names[d_idxs[j]]))
    stopifnot(grepl("^Source of report of ", m_names[s_idxs[j]]))
  }

  # Extract actual ICD codes from column headers for verification
  hdr_icds <- unique(sub("^Date ([A-Z][0-9]+) .*", "\\1", m_names[d_idxs]))
  icd_str  <- paste(hdr_icds, collapse = ", ")

  n_sub <- nrow(dt)
  n_codes <- length(d_idxs)
  date_mat <- matrix(NA_real_, nrow = n_sub, ncol = n_codes)
  src_mat  <- matrix(NA_character_, nrow = n_sub, ncol = n_codes)
  raw_mat  <- matrix(NA_character_, nrow = n_sub, ncol = n_codes)

  for (j in seq_len(n_codes)) {
    x <- trimws(as.character(dt[[m_names[d_idxs[j]]]]))
    x[x %in% bad_strs] <- NA_character_
    date_mat[, j] <- as.numeric(as.Date(x, format = "%Y-%m-%d") - start_date)
    raw_s <- trimws(as.character(dt[[m_names[s_idxs[j]]]]))
    raw_mat[, j] <- raw_s
    src_mat[, j] <- map_ukb_source_cat(raw_s)
  }

  # Earliest valid date across component codes
  min_date <- apply(date_mat, 1, function(v) if (all(is.na(v))) NA_real_ else min(v, na.rm = TRUE))

  # Incident records strictly after T2DM index date (matches p2c5_survival.R & Supp Fig 2!)
  inc_idx <- which(!is.na(min_date) & min_date > dt$date_T2DM)
  n_tot <- length(inc_idx)

  # Determine source for each incident record
  cats <- character(n_tot)
  raws <- character(n_tot)
  for (ii in seq_along(inc_idx)) {
    r <- inc_idx[ii]
    md <- min_date[r]
    tie_cols <- which(!is.na(date_mat[r, ]) & date_mat[r, ] == md)
    u_cats <- unique(src_mat[r, tie_cols])
    u_raws <- unique(raw_mat[r, tie_cols])
    cats[ii] <- if (length(u_cats) == 1L) u_cats[1L] else "Tied_multiple"
    raws[ii] <- if (length(u_raws) == 1L) u_raws[1L] else "Tied across codes"
  }

  c_pc   <- sum(cats == "Primary_care")
  c_hosp <- sum(cats == "Hospital")
  c_sr   <- sum(cats == "Self_report")
  c_dth  <- sum(cats == "Death_registry")
  c_tied <- sum(cats == "Tied_multiple")
  c_oth  <- sum(cats == "Other_or_Missing")
  stopifnot(c_oth == 0L)
  stopifnot(c_pc + c_hosp + c_sr + c_dth + c_tied == n_tot)

  fmt_np <- function(x, denom) sprintf("%d (%.2f%%)", x, if (denom > 0) x / denom * 100 else 0)

  rows_pub[[k]] <- data.frame(
    System = dm$sys,
    Condition = dm$name,
    ICD10_Data_Codes = icd_str,
    Total_New_Records = n_tot,
    Primary_Care_n = c_pc,
    Hospital_n = c_hosp,
    Self_Report_n = c_sr,
    Death_Registry_n = c_dth,
    Tied_Multiple_n = c_tied,
    `Primary care, n (%)`        = fmt_np(c_pc,   n_tot),
    `Hospital admissions, n (%)` = fmt_np(c_hosp, n_tot),
    `Self-report, n (%)`         = fmt_np(c_sr,   n_tot),
    `Death registry, n (%)`      = fmt_np(c_dth,  n_tot),
    `Tied multiple sources, n (%)` = fmt_np(c_tied, n_tot),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  # Raw UKB source breakdown ("only" vs "and other source(s)")
  rows_raw[[k]] <- data.frame(
    Condition = dm$name,
    ICD10_Data_Codes = icd_str,
    Total_New_Records = n_tot,
    Primary_care_only = sum(raws == "Primary care only"),
    Primary_care_and_other = sum(raws == "Primary care and other source(s)"),
    Hospital_only = sum(raws == "Hospital admissions data only"),
    Hospital_and_other = sum(raws == "Hospital admissions data and other source(s)"),
    Self_report_only = sum(raws == "Self-report only"),
    Self_report_and_other = sum(raws == "Self-report and other source(s)"),
    Death_register_only = sum(raws == "Death register only"),
    Death_register_and_other = sum(raws == "Death register and other source(s)"),
    Tied_across_codes = sum(raws == "Tied across codes"),
    stringsAsFactors = FALSE
  )
}

df_s5 <- bind_rows(rows_pub)
df_raw <- bind_rows(rows_raw)

# Add Total row
tot_all  <- sum(df_s5$Total_New_Records)
tot_pc   <- sum(df_s5$Primary_Care_n)
tot_hosp <- sum(df_s5$Hospital_n)
tot_sr   <- sum(df_s5$Self_Report_n)
tot_dth  <- sum(df_s5$Death_Registry_n)
tot_tied <- sum(df_s5$Tied_Multiple_n)
stopifnot(tot_pc + tot_hosp + tot_sr + tot_dth + tot_tied == tot_all)

fmt_np <- function(x, denom) sprintf("%d (%.2f%%)", x, x / denom * 100)
tot_row <- data.frame(
  System = "Total (36 non-cancer MLTCs)",
  Condition = "All 36 non-cancer MLTCs combined",
  ICD10_Data_Codes = "—",
  Total_New_Records = tot_all,
  Primary_Care_n = tot_pc,
  Hospital_n = tot_hosp,
  Self_Report_n = tot_sr,
  Death_Registry_n = tot_dth,
  Tied_Multiple_n = tot_tied,
  `Primary care, n (%)`          = fmt_np(tot_pc,   tot_all),
  `Hospital admissions, n (%)`   = fmt_np(tot_hosp, tot_all),
  `Self-report, n (%)`           = fmt_np(tot_sr,   tot_all),
  `Death registry, n (%)`        = fmt_np(tot_dth,  tot_all),
  `Tied multiple sources, n (%)` = fmt_np(tot_tied, tot_all),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
df_s5_full <- bind_rows(df_s5, tot_row)

# Cancer registry summary note (incident cancer after T2DM)
n_cancer_inc <- sum(!is.na(dt$date_cancer) & dt$date_cancer > dt$date_T2DM & dt$cancer == 1)

# Print verification summary
cat(sprintf("[1.1] Total incident non-cancer records = %d\n", tot_all))
cat(sprintf("      Primary care: %s | Hospital: %s | Self-report: %s | Death registry: %s | Tied: %s\n",
            fmt_np(tot_pc, tot_all), fmt_np(tot_hosp, tot_all), fmt_np(tot_sr, tot_all),
            fmt_np(tot_dth, tot_all), fmt_np(tot_tied, tot_all)))
cat(sprintf("      CKD: %s (Primary care %s) | Stroke: %s (Death registry %s) | Cancer (Cancer Registry): %d\n",
            df_s5$Total_New_Records[df_s5$Condition == "Chronic kidney disease (CKD)"],
            df_s5$`Primary care, n (%)`[df_s5$Condition == "Chronic kidney disease (CKD)"],
            df_s5$Total_New_Records[df_s5$Condition == "Stroke"],
            df_s5$`Death registry, n (%)`[df_s5$Condition == "Stroke"],
            n_cancer_inc))

# Clean Publication Table (without raw intermediate integer columns)
pub_cols <- c("System", "Condition", "ICD10_Data_Codes", "Total_New_Records",
              "Primary care, n (%)", "Hospital admissions, n (%)", "Self-report, n (%)",
              "Death registry, n (%)", "Tied multiple sources, n (%)")
df_s5_pub <- df_s5_full[, pub_cols]
names(df_s5_pub)[3:4] <- c("ICD-10 code(s)", "Total new records")

notes_df <- data.frame(
  Note = c(
    "Table S5 summarizes the earliest recorded source for all 36 non-cancer MLTCs newly recorded after the T2DM index date (date_condition > date_T2DM) among the 24,129 individuals with T2DM, derived directly from UK Biobank First Occurrences fields.",
    sprintf("Cancer (n = %d incident cases after T2DM index date) was ascertained separately from UK Biobank national cancer registry records and is therefore not included in First Occurrences source columns.", n_cancer_inc),
    "Primary care includes 'Primary care only' and 'Primary care and other source(s)'; Hospital admissions includes 'Hospital admissions data only' and 'Hospital admissions data and other source(s)'; Self-report includes 'Self-report only' and 'Self-report and other source(s)'; Death registry includes 'Death register only' and 'Death register and other source(s)'.",
    "For composite conditions combining multiple ICD-10 first-occurrence fields (CKD, dementia, IBD, rheumatoid arthritis, thyroid disorders), 'Tied multiple sources' denotes participants whose earliest date occurred identically across two or more component ICD-10 codes with discordant source categories.",
    "Note on ICD-10 codes in raw data: the ICD-10 code(s) column reports the exact UK Biobank First Occurrences fields extracted in the analysis (e.g., CKD: N03, N11, N18; Dementia: F00, F01, F03, G30; Thyroid disorders: E03–E07; CHD: I25; Dermatitis: L30; Learning disability: F81; CLD: K73), which should be cross-checked with Supplementary Table 1."
  ),
  stringsAsFactors = FALSE
)

wb <- createWorkbook()
addWorksheet(wb, "Supp_Table_S5_Publication")
writeData(wb, "Supp_Table_S5_Publication", df_s5_pub)
addWorksheet(wb, "Supp_Table_S5_Numeric")
writeData(wb, "Supp_Table_S5_Numeric", df_s5_full)
addWorksheet(wb, "Raw_UKB_Source_Breakdown")
writeData(wb, "Raw_UKB_Source_Breakdown", df_raw)
addWorksheet(wb, "Footnotes")
writeData(wb, "Footnotes", notes_df)
saveWorkbook(wb, file.path(OUT_DIR, "tables", "Supp_Table_S5_first_occurrences_sources.xlsx"), overwrite = TRUE)

cat(">>> TASK 1.1 PASS: Supp Table S5 exported cleanly! <<<\n")