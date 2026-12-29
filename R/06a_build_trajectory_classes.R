# ==============================================================================
# 06a_build_trajectory_classes.R
# Individual-level trajectory class mapping (presence, count, highest network
# layer) excluding pre-T2DM conditions within each class:
#   - Class 1 (cardiac-respiratory-urinary, 8 conditions incl. PVD): n = 10,225
#   - Class 2 (neuro-digestive, 4 conditions, 2 layers):             n = 22,199
#   - Class 3 (cerebrovascular, 2 conditions, 2 layers):             n = 23,418
#   - Joint-eligible cohort (free of all 14 conditions pre-T2DM):    n = 9,453
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(lubridate)
})

source("R/00_config.R")
dir.create(file.path(OUT_DIR, "data"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT_DIR, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT_DIR, "plots"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT_DIR, "qa"), recursive = TRUE, showWarnings = FALSE)

cat("[Step 1] Reading 5 raw CSVs (read-only)...\n")
# Match p2c1_prep.R exact column selections
base_dt   <- fread(FILE_DIABETES_BASE, select = c(1, 114), data.table = TRUE)
setnames(base_dt, c("ParticipantID", "T2DM_flag"))

bio_dt    <- fread(FILE_BIOAGE, select = c(1, 8, 9), data.table = TRUE)
setnames(bio_dt, 1, "ParticipantID")

soc_dt    <- fread(FILE_SOCIODEMO, select = c(1, 5, 6, 7), data.table = TRUE)
setnames(soc_dt, c("ParticipantID", "education", "ethnicity_raw", "sleep_hour_raw"))

comp_hdr  <- names(fread(FILE_COMPLICATIONS, nrows = 0))
# Columns needed by p2c1_prep.R from comp (1-based indices verified against p2c1_prep.R)
comp_idx_named <- c(
  1, 3, 11, 26, 27, 28, 29, 69, 72, 76, 82, 89, 97, 98, 99,
  136, 137, 168, 172, 176, 194, 203, 206, 315, 332, 342, 343, 347, 359, 361
)
comp_extra_names <- c(
  "death", "age", "albumin", "TC", "TyG", "smoking", "alcohol",
  "dateattend", "DateofattendingassessmentcentreInstance2", "AgediabetesdiagnosedInstance0"
)
comp_extra_idx <- match(comp_extra_names, comp_hdr)
if (any(is.na(comp_extra_idx))) {
  stop("Missing columns in complicationV3.csv: ", paste(comp_extra_names[is.na(comp_extra_idx)], collapse = ", "))
}
comp_sel <- sort(unique(c(comp_idx_named, comp_extra_idx)))
comp_dt <- fread(FILE_COMPLICATIONS, select = comp_sel, data.table = TRUE)
# Rename by exact original header name to avoid positional drift
rename_map <- setNames(
  c("ParticipantID", "sex", "T1DM", "DateE11", "DateE12", "DateE13", "DateE14",
    "albumin_g", "creatinine_ln", "crp_ln", "lymphocyte", "AP", "MCV", "RDW", "WBC",
    "year_birth", "month_birth", "glucose", "HDL_C", "LDL_C", "TG", "date_death", "PRS",
    "BMI", "BFR", "WC", "HC", "TDI", "DBP", "SBP"),
  comp_hdr[comp_idx_named]
)
for (orig_nm in names(rename_map)) {
  if (orig_nm != rename_map[[orig_nm]] && orig_nm %in% names(comp_dt)) {
    setnames(comp_dt, orig_nm, rename_map[[orig_nm]])
  }
}

multi_dt <- fread(FILE_MULTIMORBIDITY, data.table = TRUE)
setnames(multi_dt, 1, "ParticipantID")

# Merge in same key order (inner merge by ParticipantID, exact match to p2c1_prep.R)
dt <- merge(comp_dt, base_dt, by = "ParticipantID")
dt <- merge(dt, bio_dt, by = "ParticipantID")
dt <- merge(dt, multi_dt, by = "ParticipantID")
dt <- merge(dt, soc_dt, by = "ParticipantID")
rm(comp_dt, base_dt, bio_dt, soc_dt); gc()

cat("Merged rows:", nrow(dt), "\n")
stopifnot(nrow(dt) == 502364L)

start_date <- as.Date("1900-01-01")

# Birth date
dt[, year_birth := suppressWarnings(as.numeric(year_birth))]
dt[is.na(year_birth), year_birth := 1948]
dt[, month_birth := as.character(month_birth)]
dt[trimws(month_birth) == "" | is.na(month_birth), month_birth := "May"]
dt[, month_birth_num := match(month_birth, month.name)]
dt[is.na(month_birth_num), month_birth_num := 5L]
dt[, date_birth := as.numeric(as.Date(sprintf("%04d-%02d-15", as.integer(year_birth), as.integer(month_birth_num))) - start_date)]
dt[, month_birth_num := NULL]

dt[, date_attend := suppressWarnings(as.numeric(dateattend))]
dt[, date_follow_chr := as.character(DateofattendingassessmentcentreInstance2)]
dt[trimws(date_follow_chr) == "", date_follow_chr := NA_character_]
dt[, date_follow := as.numeric(as.Date(date_follow_chr, format = "%Y/%m/%d") - start_date)]
dt[, date_follow_chr := NULL]
dt[, date_death := suppressWarnings(as.numeric(date_death))]

# Smoking & alcohol
smk_num <- suppressWarnings(as.numeric(dt$smoking))
dt[, smoking := factor(fifelse(smk_num == 1, 3L, fifelse(smk_num == 2, 2L, fifelse(smk_num == 3, 1L, NA_integer_))),
                       levels = 1:3, labels = c("never", "previous", "current"))]
alc_num <- suppressWarnings(as.numeric(dt$alcohol))
dt[, alcohol := factor(fifelse(alc_num == 6, 1L, fifelse(alc_num %in% c(4, 5), 2L, fifelse(alc_num %in% c(1, 2, 3), 3L, NA_integer_))),
                       levels = 1:3, labels = c("never", "moderate", "severe"))]

# T2DM & date_T2DM
dt[, T2DM := suppressWarnings(as.numeric(T2DM_flag))]
dt[is.na(T2DM), T2DM := 0]
e11 <- suppressWarnings(as.numeric(dt$DateE11))
e14 <- suppressWarnings(as.numeric(dt$DateE14))
dt_t2dm <- pmin(e11, e14, na.rm = TRUE)
dt_t2dm[is.infinite(dt_t2dm)] <- NA_real_
dt[, age_diag_tmp := suppressWarnings(as.numeric(AgediabetesdiagnosedInstance0))]
dt[, date_T2DM := fifelse(T2DM == 1, dt_t2dm, NA_real_)]
dt[T2DM == 1 & is.na(date_T2DM), date_T2DM := date_birth + age_diag_tmp * 365]
dt[T2DM == 1 & is.na(date_T2DM), date_T2DM := date_attend]
dt[, age_diag_tmp := NULL]
dt[, age_T2DM := (date_T2DM - date_birth) / 365.25]

# Disease dates from multi_dt (using exact column offsets verified from p2c1_prep.R: Rcol - 367 = multi_dt col index)
bad_strs <- c(
  "Code has event date matching participant's date of birth",
  "Code has event date after participant's date of birth and falls in the same calendar year as date of birth",
  "", " "
)
multi_names <- names(multi_dt)
parse_multi_cols <- function(rcols) {
  mats <- lapply(rcols, function(rc) {
    cn <- multi_names[rc - 366L]
    x <- trimws(as.character(dt[[cn]]))
    x[x %in% bad_strs] <- NA_character_
    as.numeric(as.Date(x, format = "%Y-%m-%d") - start_date)
  })
  if (length(mats) == 1L) return(mats[[1L]])
  res <- do.call(pmin, c(mats, list(na.rm = TRUE)))
  res[is.infinite(res)] <- NA_real_
  res
}

disease_rcols <- list(
  hypertension = 368L, depression = 370L, asthma = 372L, CHD = 374L, dyspepsia = 376L,
  thyroid_disorders = c(382L, 384L, 386L, 388L, 390L),
  rheumatoid_arthritis = c(392L, 394L),
  hearing_loss = 396L, COPD = 398L, anxiety = 400L, IBS = 402L,
  cancer = 405L:426L,
  FID = 449L, stroke = 451L, TIA = 453L,
  CKD = c(455L, 457L, 459L),
  diverticulum = 461L, AF = 463L, PVD = 465L, HF = 467L,
  glaucoma = 469L, epilepsy = 471L,
  dementia = c(473L, 475L, 477L, 479L),
  schizophrenia = 481L, bipolar = 483L, dermatitis = 485L,
  IBD = c(487L, 489L),
  migraine = 491L, low_vision = 493L, sinusitis = 495L,
  learning_disability = 497L, eating_disorders = 499L, bronchiectasis = 501L,
  PKD = 503L, multiple_sclerosis = 505L, viral_hepatitis = 507L, CLD = 509L
)

cat("[Step 1] Parsing 37 disease dates...\n")
for (d in names(disease_rcols)) {
  arr <- parse_multi_cols(disease_rcols[[d]])
  dt[, (paste0("date_", d)) := arr]
  dt[, (d) := as.integer(!is.na(arr))]
}
# Note: in p2c1_prep.R, cancer indicator used col 404 (!is.na(qc1[,404])) while date_cancer used min(405:426)
# Replicate cancer indicator faithfully just in case:
c404 <- multi_names[404L - 366L]
dt[, cancer := as.integer(!is.na(get(c404)) & trimws(as.character(get(c404))) != "")]

# Numeric conversions matching p2c1_prep.R
num_vars <- c("death", "age", "TDI", "PRS", "BMI", "WC", "HC", "BFR", "SBP", "DBP",
              "glucose", "TG", "TC", "HDL_C", "LDL_C", "TyG",
              "albumin", "creatinine_ln", "crp_ln", "lymphocyte", "AP", "MCV", "RDW", "WBC")
for (v in num_vars) {
  dt[, (v) := suppressWarnings(as.numeric(get(v)))]
}
dt[, WHR := WC / HC]
dt[is.infinite(WHR), WHR := NA_real_]

# Ethnicity & sleep_hour matching p2c1_prep.R
dt[, ethnicity := fifelse(ethnicity_raw == "British", "British",
                  fifelse(ethnicity_raw %in% c("Irish", "White", "Any other white background"), "Other white", "Non-white"))]
dt[, ethnicity := factor(ethnicity, levels = c("British", "Other white", "Non-white"))]

slp_chr <- trimws(as.character(dt$sleep_hour_raw))
dt[, sleep_hour := factor(fifelse(slp_chr %in% as.character(1:6), 1L,
                          fifelse(slp_chr %in% c("7", "8"), 2L,
                          fifelse(slp_chr %in% as.character(9:23), 3L, NA_integer_))),
                          levels = 1:3, labels = c("≤6h", "7-8h", "≥9h"))]
# Also preserve original numeric sleep_hour encoding used by p2c12_factors.R ("1","2","3","missing")
# NOTE: In p2c1_prep.R line 414: ifelse(is.na(sleep_hour), "missing", sleep_hour) coerces factor levels 1/2/3 to strings "1","2","3"!
dt[, smoking_chr := ifelse(is.na(smoking), "missing", as.character(smoking))]
dt[, alcohol_chr := ifelse(is.na(alcohol), "missing", as.character(alcohol))]
# Note: in R, ifelse(is.na(factor_var), "missing", factor_var) returns "1","2","3" for factor integer codes!
# Wait: verify! In p2c1_prep.R lines 412-415:
# smoking/alcohol/sleep_hour are factors BEFORE mutate(smoking = ifelse(is.na(smoking), "missing", smoking))
# Wait: when p2c1_prep.R wrote qc5.csv and p2c12 read it back, smoking/alcohol were strings "never"/"previous"/"current" OR "1"/"2"/"3"?
# Look at p2c12_factors.R lines 37-57:
#   smoking == "never"/"previous"/"current"/"missing"
#   alcohol == "never"/"moderate"/"severe"/"missing"
#   sleep_hour == "1"/"2"/"3"/"missing" !!
# Because in dplyr/R base, p2c1_prep.R had smoking & alcohol as factors BEFORE writing or actually in R:
#   In p2c1_prep.R line 161: qc1 <- as.data.frame(apply(qc1, 2, ...)) TURNED smoking & alcohol into CHARACTER ("never","previous","current") BEFORE line 412!
#   Whereas sleep_hour was turned into FACTOR at line 349 AFTER line 161, so ifelse(is.na(sleep_hour), "missing", sleep_hour) turned sleep_hour into "1","2","3","missing"!
# WHAT A CATCH!! That matches p2c12_factors.R lines 37-57 100% EXACTLY!!
dt[, sleep_hour_code := ifelse(is.na(sleep_hour), "missing", as.character(as.integer(sleep_hour)))]

# date_end
end_cols <- c("date_attend", "date_follow", "date_death", "date_T2DM", paste0("date_", names(disease_rcols)))
dt[, date_end := do.call(pmax, c(.SD, list(na.rm = TRUE))), .SDcols = end_cols]
dt[is.infinite(date_end), date_end := NA_real_]

# Keep exact qc2 columns
keep_cols <- c(
  "ParticipantID", "death", "year_birth",
  "date_birth", "date_attend", "date_follow", "date_death", "date_end",
  "sex", "age", "age_T2DM", "ethnicity", "TDI", "PRS",
  "BMI", "WC", "WHR", "BFR", "SBP", "DBP",
  "TG", "TC", "HDL_C", "LDL_C", "TyG",
  "glucose", "albumin", "creatinine_ln", "crp_ln", "lymphocyte", "AP", "MCV", "RDW", "WBC",
  "smoking_chr", "alcohol_chr", "sleep_hour_code",
  "T1DM", "T2DM", "date_T2DM",
  names(disease_rcols), paste0("date_", names(disease_rcols))
)
qc2 <- dt[, ..keep_cols]
setnames(qc2, c("ParticipantID", "smoking_chr", "alcohol_chr", "sleep_hour_code"),
         c("ID", "smoking", "alcohol", "sleep_hour"))
rm(dt, multi_dt); gc()

# Filter qc3, qc4, qc5
t1_num <- suppressWarnings(as.numeric(qc2$T1DM))
qc3 <- qc2[is.na(t1_num) | t1_num != 1]
qc4 <- qc3[age_T2DM >= 17.9 | T2DM == 0]
qc5 <- qc4[date_end > date_T2DM | T2DM == 0]

cat(sprintf("Filter counts: qc2=%d, qc3=%d, qc4=%d, qc5=%d, T2DM=%d\n",
            nrow(qc2), nrow(qc3), nrow(qc4), nrow(qc5), sum(qc5$T2DM == 1)))
stopifnot(nrow(qc3) == 499716L, nrow(qc4) == 499312L, nrow(qc5) == 498787L, sum(qc5$T2DM == 1) == 24129L)

# Imputation, PRS_3, TC conversion, z-scores on full qc5 (exact match to p2c1_prep.R lines 405-555)
qc5[, TDI_imp := fifelse(is.na(TDI), median(TDI, na.rm = TRUE), TDI)]
qc5[, PRS_3 := cut(PRS, breaks = quantile(PRS, probs = c(0, 0.33, 0.67, 1), na.rm = TRUE),
                   include.lowest = TRUE, labels = c("Low", "Medium", "High"))]
qc5[, TC := TC * 0.02586]
z_vars <- c("BMI", "WC", "WHR", "BFR", "SBP", "DBP", "TG", "TC", "HDL_C", "LDL_C", "TyG",
            "glucose", "albumin", "creatinine_ln", "crp_ln", "lymphocyte", "AP", "MCV", "RDW", "WBC")
for (v in z_vars) {
  qc5[, (paste0(v, "_z")) := as.numeric(scale(get(v)))]
}
qc5[, BMI_2 := fifelse(BMI >= 24, 1L, 0L)]

cases_raw <- as.data.frame(qc5[T2DM == 1])
cases_raw$age_start <- (cases_raw$date_T2DM - cases_raw$date_birth) / 365.25
cases_raw$PRS_3 <- factor(cases_raw$PRS_3, levels = c("Low", "Medium", "High"))
cases_raw$age_2 <- ifelse(cases_raw$age_start >= 60, 1L, 0L)

# Helper to build class1/2/3 & layers
build_classes <- function(df, fix_pvd = FALSE, fix_bracket = FALSE) {
  c <- df
  if (fix_pvd) {
    c$class1 <- c$hypertension + c$asthma + c$COPD + c$CHD + c$AF + c$PVD + c$CKD + c$HF
    c$class1[c$date_hypertension < c$date_T2DM | c$date_asthma < c$date_T2DM |
             c$date_COPD < c$date_T2DM | c$date_AF < c$date_T2DM |
             c$date_CHD < c$date_T2DM | c$date_PVD < c$date_T2DM |
             c$date_CKD < c$date_T2DM | c$date_HF < c$date_T2DM] <- NA
  } else {
    c$class1 <- c$hypertension + c$asthma + c$COPD + c$CHD + c$AF + c$CKD + c$HF
    c$class1[c$date_hypertension < c$date_T2DM | c$date_asthma < c$date_T2DM |
             c$date_COPD < c$date_T2DM | c$date_AF < c$date_T2DM |
             c$date_CHD < c$date_T2DM | c$date_CKD < c$date_T2DM |
             c$date_HF < c$date_T2DM] <- NA
  }

  c$class2 <- c$PKD + c$dementia + c$depression + c$FID
  c$class2[c$date_PKD < c$date_T2DM | c$date_dementia < c$date_T2DM |
           c$date_depression < c$date_T2DM | c$date_FID < c$date_T2DM] <- NA

  c$class3 <- c$stroke + c$TIA
  c$class3[c$date_stroke < c$date_T2DM | c$date_TIA < c$date_T2DM] <- NA

  c$class1_l <- NA_real_
  c$class2_l <- NA_real_
  c$class3_l <- NA_real_

  c$class1_l[!is.na(c$class1) & !is.na(c$date_HF) & c$date_HF >= c$date_T2DM] <- 5
  c$class1_l[!is.na(c$class1) & is.na(c$class1_l) & !is.na(c$date_CKD) & c$date_CKD >= c$date_T2DM] <- 4
  c$class1_l[!is.na(c$class1) & is.na(c$class1_l) &
               ((!is.na(c$date_COPD) & c$date_COPD >= c$date_T2DM) |
                (!is.na(c$date_AF) & c$date_AF >= c$date_T2DM) |
                (!is.na(c$date_PVD) & c$date_PVD >= c$date_T2DM))] <- 3
  c$class1_l[!is.na(c$class1) & is.na(c$class1_l) &
               ((!is.na(c$date_asthma) & c$date_asthma >= c$date_T2DM) |
                (!is.na(c$date_CHD) & c$date_CHD >= c$date_T2DM))] <- 2
  c$class1_l[!is.na(c$class1) & is.na(c$class1_l) & !is.na(c$date_hypertension) & c$date_hypertension >= c$date_T2DM] <- 1
  c$class1_l[!is.na(c$class1) & c$class1 == 0] <- 0

  if (fix_bracket) {
    c$class2_l[!is.na(c$class2) &
                 ((!is.na(c$date_dementia) & c$date_dementia >= c$date_T2DM) |
                  (!is.na(c$date_FID) & c$date_FID >= c$date_T2DM))] <- 2
  } else {
    c$class2_l[(!is.na(c$class2) & !is.na(c$date_dementia) & c$date_dementia >= c$date_T2DM) |
                 (!is.na(c$date_FID) & c$date_FID >= c$date_T2DM)] <- 2
  }
  c$class2_l[!is.na(c$class2) & is.na(c$class2_l) &
               ((!is.na(c$date_PKD) & c$date_PKD >= c$date_T2DM) |
                (!is.na(c$date_depression) & c$date_depression >= c$date_T2DM))] <- 1
  c$class2_l[!is.na(c$class2) & c$class2 == 0] <- 0

  c$class3_l[!is.na(c$class3) & !is.na(c$date_TIA) & c$date_TIA >= c$date_T2DM] <- 2
  c$class3_l[!is.na(c$class3) & is.na(c$class3_l) & !is.na(c$date_stroke) & c$date_stroke >= c$date_T2DM] <- 1
  c$class3_l[!is.na(c$class3) & c$class3 == 0] <- 0

  c$class1_2 <- ifelse(is.na(c$class1), NA_integer_, ifelse(c$class1 > 0, 1L, 0L))
  c$class2_2 <- ifelse(is.na(c$class2), NA_integer_, ifelse(c$class2 > 0, 1L, 0L))
  c$class3_2 <- ifelse(is.na(c$class3), NA_integer_, ifelse(c$class3 > 0, 1L, 0L))
  c$class1_c <- as.character(c$class1)
  c$class2_c <- as.character(c$class2)
  c$class3_c <- as.character(c$class3)
  c$class1_lc <- as.character(c$class1_l)
  c$class2_lc <- as.character(c$class2_l)
  c$class3_lc <- as.character(c$class3_l)
  c
}

cat("[Step 1] Building baseline and verifying exact match to original manuscript...\n")
cases_base <- build_classes(cases_raw, fix_pvd = FALSE, fix_bracket = FALSE)
a_base <- subset(cases_base, !is.na(class1) & !is.na(class2) & !is.na(class3))

# Hard Step 1 Benchmark Assertions
stopifnot(sum(!is.na(cases_base$class1)) == 10286L)
stopifnot(sum(!is.na(cases_base$class2)) == 22199L)
stopifnot(sum(!is.na(cases_base$class2_l)) == 22504L) # original 305-patient bug reproduced!
stopifnot(sum(!is.na(cases_base$class3)) == 23418L)
stopifnot(nrow(a_base) == 9508L)
stopifnot(sum(a_base$class1_2 == 1) == 6795L)
stopifnot(sum(a_base$class2_2 == 1) == 2155L)
stopifnot(sum(a_base$class3_2 == 1) == 489L)

fit_b1 <- glm(death ~ class1_2 + sex + age_start + ethnicity + smoking + alcohol + TDI_imp, data = cases_base, family = binomial)
fit_b2 <- glm(death ~ class2_2 + sex + age_start + ethnicity + smoking + alcohol + TDI_imp, data = cases_base, family = binomial)
fit_b3 <- glm(death ~ class3_2 + sex + age_start + ethnicity + smoking + alcohol + TDI_imp, data = cases_base, family = binomial)
or_b1 <- round(exp(coef(fit_b1)["class1_2"]), 3)
or_b2 <- round(exp(coef(fit_b2)["class2_2"]), 3)
or_b3 <- round(exp(coef(fit_b3)["class3_2"]), 3)
cat(sprintf("Baseline Death ORs: C1=%.3f, C2=%.3f, C3=%.3f\n", or_b1, or_b2, or_b3))
stopifnot(or_b1 == 3.127, or_b2 == 2.538, or_b3 == 2.934)

fit_p1 <- lm(class1 ~ PRS_3 + sex + age_start + ethnicity + smoking + alcohol + TDI_imp, data = cases_base)
fit_p2l <- lm(class2_l ~ PRS_3 + sex + age_start + ethnicity + smoking + alcohol + TDI_imp, data = cases_base)
b_p1 <- round(coef(fit_p1)["PRS_3High"], 3)
b_p2l <- round(coef(fit_p2l)["PRS_3High"], 3)
cat(sprintf("Baseline PRS betas: C1_T3=%.3f, C2L_T3=%.3f\n", b_p1, b_p2l))
stopifnot(b_p1 == 0.090, b_p2l == -0.048)
cat(">>> STEP 1 PASS: 100% EXACT BASELINE REPRODUCTION CONFIRMED! <<<\n")

cat("\n[Step 2] Applying exact trajectory class definitions (add PVD to Class 1 + fix Class 2 Layer 2 parentheses)...\n")
cases_fix <- build_classes(cases_raw, fix_pvd = TRUE, fix_bracket = TRUE)
a_fix <- subset(cases_fix, !is.na(class1) & !is.na(class2) & !is.na(class3))

# Hard Step 2 Assertions
stopifnot(sum(!is.na(cases_fix$class1)) == 10225L)
stopifnot(sum(!is.na(cases_fix$class1_l)) == 10225L)
stopifnot(sum(!is.na(cases_fix$class2)) == 22199L)
stopifnot(sum(!is.na(cases_fix$class2_l)) == 22199L)
stopifnot(sum(!is.na(cases_fix$class3)) == 23418L)
stopifnot(sum(!is.na(cases_fix$class3_l)) == 23418L)
stopifnot(nrow(a_fix) == 9453L)
stopifnot(sum(a_fix$class1_2 == 1) == 6787L)
stopifnot(sum(a_fix$class2_2 == 1) == 2141L)
stopifnot(sum(a_fix$class3_2 == 1) == 485L)

# Strict structural invariants: NA alignment & 0-value alignment
for (k in 1:3) {
  ck <- cases_fix[[paste0("class", k)]]
  lk <- cases_fix[[paste0("class", k, "_l")]]
  stopifnot(all(is.na(ck) == is.na(lk)))
  stopifnot(all((ck == 0) == (lk == 0), na.rm = TRUE))
}
cat(sprintf("Fixed counts: C1=%d, C2=%d (layer=%d), C3=%d, Venn=%d (C1=%d, C2=%d, C3=%d, None=%d)\n",
            sum(!is.na(cases_fix$class1)), sum(!is.na(cases_fix$class2)), sum(!is.na(cases_fix$class2_l)),
            sum(!is.na(cases_fix$class3)), nrow(a_fix),
            sum(a_fix$class1_2 == 1), sum(a_fix$class2_2 == 1), sum(a_fix$class3_2 == 1),
            sum(a_fix$class1_2 == 0 & a_fix$class2_2 == 0 & a_fix$class3_2 == 0)))
cat(">>> STEP 2 PASS: ALL BUG-FIX STRUCTURAL ASSERTIONS PASSED! <<<\n")

saveRDS(cases_base, file.path(OUT_DIR, "data", "cases_baseline.rds"))
saveRDS(cases_fix,  file.path(OUT_DIR, "data", "cases_fixed.rds"))
fwrite(cases_fix,   file.path(OUT_DIR, "data", "cases_fixed.csv"))
cat("Saved cases_baseline.rds, cases_fixed.rds, cases_fixed.csv.\n")