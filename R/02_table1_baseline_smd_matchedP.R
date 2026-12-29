# ==============================================================================
# 02_table1_baseline_smd_matchedP.R
# Vectorized cohort preparation, exact 1:8 matched cohort construction
# (n = 217,161), and Table 1 with absolute SMD and 1:8 matched-stratum LRT
# P values (linear mixed-effects LRT for continuous; conditional logistic LRT
# for categorical variables).
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(survival)
  library(lme4)
  library(openxlsx)
})

source("R/00_config.R")

# ------------------------------------------------------------------------------
# 1. Build Full qc5 (498,787) Identically to p2c1_prep.R & 01_reproduce_baseline
# ------------------------------------------------------------------------------
cat("[1.2] Reading 5 raw CSVs (read-only) to build full qc5 (498,787)...\n")
base_dt  <- fread(FILE_DIABETES_BASE, select = c(1, 114), data.table = TRUE)
setnames(base_dt, c("ParticipantID", "T2DM_flag"))

bio_dt   <- fread(FILE_BIOAGE, select = c(1, 8, 9), data.table = TRUE)
setnames(bio_dt, 1, "ParticipantID")

soc_dt   <- fread(FILE_SOCIODEMO, select = c(1, 5, 6, 7), data.table = TRUE)
setnames(soc_dt, c("ParticipantID", "education", "ethnicity_raw", "sleep_hour_raw"))

comp_hdr <- names(fread(FILE_COMPLICATIONS, nrows = 0))
comp_idx_named <- c(
  1, 3, 11, 26, 27, 28, 29, 69, 72, 76, 82, 89, 97, 98, 99,
  136, 137, 168, 172, 176, 194, 203, 206, 315, 332, 342, 343, 347, 359, 361
)
comp_extra_names <- c(
  "death", "age", "albumin", "TC", "TyG", "smoking", "alcohol",
  "dateattend", "DateofattendingassessmentcentreInstance2", "AgediabetesdiagnosedInstance0"
)
comp_sel <- sort(unique(c(comp_idx_named, match(comp_extra_names, comp_hdr))))
comp_dt <- fread(FILE_COMPLICATIONS, select = comp_sel, data.table = TRUE)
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

dt <- merge(comp_dt, base_dt, by = "ParticipantID")
dt <- merge(dt, bio_dt, by = "ParticipantID")
dt <- merge(dt, multi_dt, by = "ParticipantID")
dt <- merge(dt, soc_dt, by = "ParticipantID")
rm(comp_dt, base_dt, bio_dt, soc_dt); gc()
setorder(dt, ParticipantID)
stopifnot(nrow(dt) == 502364L)

start_date <- as.Date("1900-01-01")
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

smk_num <- suppressWarnings(as.numeric(dt$smoking))
dt[, smoking := factor(fifelse(smk_num == 1, 3L, fifelse(smk_num == 2, 2L, fifelse(smk_num == 3, 1L, NA_integer_))),
                       levels = 1:3, labels = c("never", "previous", "current"))]
alc_num <- suppressWarnings(as.numeric(dt$alcohol))
dt[, alcohol := factor(fifelse(alc_num == 6, 1L, fifelse(alc_num %in% c(4, 5), 2L, fifelse(alc_num %in% c(1, 2, 3), 3L, NA_integer_))),
                       levels = 1:3, labels = c("never", "moderate", "severe"))]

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

for (d in names(disease_rcols)) {
  arr <- parse_multi_cols(disease_rcols[[d]])
  dt[, (paste0("date_", d)) := arr]
  dt[, (d) := as.integer(!is.na(arr))]
}
c404 <- multi_names[404L - 366L]
dt[, cancer := as.integer(!is.na(get(c404)) & trimws(as.character(get(c404))) != "")]

num_vars <- c("death", "age", "TDI", "PRS", "BMI", "WC", "HC", "BFR", "SBP", "DBP",
              "glucose", "TG", "TC", "HDL_C", "LDL_C", "TyG",
              "albumin", "creatinine_ln", "crp_ln", "lymphocyte", "AP", "MCV", "RDW", "WBC")
for (v in num_vars) dt[, (v) := suppressWarnings(as.numeric(get(v)))]
dt[, WHR := WC / HC]
dt[is.infinite(WHR), WHR := NA_real_]

dt[, ethnicity := fifelse(ethnicity_raw == "British", "British",
                  fifelse(ethnicity_raw %in% c("Irish", "White", "Any other white background"), "Other white", "Non-white"))]
dt[, ethnicity := factor(ethnicity, levels = c("British", "Other white", "Non-white"))]

slp_chr <- trimws(as.character(dt$sleep_hour_raw))
dt[, sleep_hour := factor(fifelse(slp_chr %in% as.character(1:6), 1L,
                          fifelse(slp_chr %in% c("7", "8"), 2L,
                          fifelse(slp_chr %in% as.character(9:23), 3L, NA_integer_))),
                          levels = 1:3, labels = c("≤6h", "7-8h", "≥9h"))]
dt[, smoking_chr := ifelse(is.na(smoking), "missing", as.character(smoking))]
dt[, alcohol_chr := ifelse(is.na(alcohol), "missing", as.character(alcohol))]
dt[, sleep_hour_code := ifelse(is.na(sleep_hour), "missing", as.character(as.integer(sleep_hour)))]

end_cols <- c("date_attend", "date_follow", "date_death", "date_T2DM", paste0("date_", names(disease_rcols)))
dt[, date_end := do.call(pmax, c(.SD, list(na.rm = TRUE))), .SDcols = end_cols]
dt[is.infinite(date_end), date_end := NA_real_]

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

t1_num <- suppressWarnings(as.numeric(qc2$T1DM))
qc5 <- qc2[(is.na(t1_num) | t1_num != 1) & (age_T2DM >= 17.9 | T2DM == 0) & (date_end > date_T2DM | T2DM == 0)]
stopifnot(nrow(qc5) == 498787L, sum(qc5$T2DM == 1) == 24129L)

qc5[, TDI_imp := fifelse(is.na(TDI), median(TDI, na.rm = TRUE), TDI)]
qc5[, TC := TC * 0.02586]
# Match p2c2_prop_score.R exactly
ps_mod <- glm(T2DM ~ sex + TDI_imp + ethnicity, data = qc5, family = binomial)
qc5[, propensity_score := predict(ps_mod, type = "response")]
cat("[1.2] Propensity score model fitted on 498,787 participants.\n")

# ------------------------------------------------------------------------------
# 2. Fast Bit-Exact Reproduction of p2c3_match_near.R (1:8 Nearest PS within year_birth)
# ------------------------------------------------------------------------------
cat("[1.2] Running fast exact 1:8 nearest PS matching (set.seed(1), year_birth buckets)...\n")
qc5_df <- as.data.frame(qc5)
cases_df <- qc5_df[qc5_df$T2DM == 1, , drop = FALSE]
ctrl_df  <- qc5_df[qc5_df$T2DM == 0, , drop = FALSE]

# Sort cases identically to dplyr::arrange(desc(propensity_score)) (stable on ties)
cases_sort <- cases_df[order(-cases_df$propensity_score, seq_len(nrow(cases_df))), , drop = FALSE]

# Bucket controls by year_birth preserving exact row order (sorted by ID)
yb_keys <- sort(unique(ctrl_df$year_birth))
buckets <- list()
for (yb in yb_keys) {
  idx <- which(ctrl_df$year_birth == yb)
  buckets[[as.character(yb)]] <- list(
    row_idx = idx,
    ps      = ctrl_df$propensity_score[idx],
    de      = ctrl_df$date_end[idx],
    used    = rep(FALSE, length(idx))
  )
}

set.seed(1)
n_cases <- nrow(cases_sort)
matched_ctrl_rows <- integer(n_cases * 8L)
matched_case_id   <- numeric(n_cases * 8L)
matched_date_st   <- numeric(n_cases * 8L)
matched_diff      <- numeric(n_cases * 8L)
pos <- 0L

t0 <- proc.time()
for (i in seq_len(n_cases)) {
  yb_chr <- as.character(cases_sort$year_birth[i])
  bk <- buckets[[yb_chr]]
  if (is.null(bk)) next
  ct <- cases_sort$date_T2DM[i]
  cp <- cases_sort$propensity_score[i]

  avail <- which(!bk$used & bk$de > ct)
  if (length(avail) < 8L) next

  diffs <- abs(bk$ps[avail] - cp)
  ord   <- order(diffs, avail) # stable order matching dplyr::arrange(diff)
  d8    <- diffs[ord[8L]]
  # Exact match to filter(row_number() <= 8 | diff == diff[8])
  keep_k <- ord[seq_len(length(ord)) <= 8L | diffs[ord] == d8]
  cand   <- avail[keep_k]
  fut    <- as.numeric(bk$de[cand] - ct)

  # Exact match to dplyr::sample_n(8, weight = follow_up_time)
  pick_local <- sample.int(length(cand), 8L, replace = FALSE, prob = fut)
  chosen <- cand[pick_local]

  bk$used[chosen] <- TRUE
  buckets[[yb_chr]] <- bk

  rng <- (pos + 1L):(pos + 8L)
  matched_ctrl_rows[rng] <- bk$row_idx[chosen]
  matched_case_id[rng]   <- cases_sort$ID[i]
  matched_date_st[rng]   <- ct
  matched_diff[rng]      <- abs(bk$ps[chosen] - cp)
  pos <- pos + 8L
}
cat(sprintf("[1.2] Matched %d controls across %d cases in %.1fs.\n", pos, n_cases, (proc.time() - t0)[3]))
stopifnot(pos == 193032L)

matched_ctrls <- ctrl_df[matched_ctrl_rows, , drop = FALSE]
matched_ctrls$diff           <- matched_diff
matched_ctrls$date_start     <- matched_date_st
matched_ctrls$follow_up_time <- as.numeric(matched_ctrls$date_end - matched_ctrls$date_start)
matched_ctrls$case_id        <- matched_case_id

cases_out <- cases_df
cases_out$diff           <- NA_real_
cases_out$date_start     <- cases_out$date_T2DM
cases_out$follow_up_time <- as.numeric(cases_out$date_end - cases_out$date_start)
cases_out$case_id        <- cases_out$ID

data2 <- rbind(cases_out, matched_ctrls)
data2$age_start   <- (data2$date_start - data2$date_birth) / 365.25
data2$year_follow <- data2$follow_up_time / 365.25

stopifnot(nrow(data2) == 217161L, sum(data2$T2DM == 1) == 24129L, sum(data2$T2DM == 0) == 193032L)

# Verify exact baseline reproduction against fin2 Table 1 anchors!
m_ctrl <- data2[data2$T2DM == 0, ]
cat(sprintf("[1.2] Table 1 Anchor Check (Matched controls vs fin2):\n"))
cat(sprintf("      follow-up: %.2f (%.2f) [fin2: 12.91 (7.84)]\n", mean(m_ctrl$year_follow), sd(m_ctrl$year_follow)))
cat(sprintf("      Female: %d (%.1f%%) [fin2: 105432 (54.6%%)]\n", sum(m_ctrl$sex == "Female"), mean(m_ctrl$sex == "Female")*100))
cat(sprintf("      British: %d (%.1f%%) [fin2: 165630 (85.8%%)]\n", sum(m_ctrl$ethnicity == "British"), mean(m_ctrl$ethnicity == "British")*100))
cat(sprintf("      Non-white: %d (%.1f%%) [fin2: 19395 (10.0%%)]\n", sum(m_ctrl$ethnicity == "Non-white"), mean(m_ctrl$ethnicity == "Non-white")*100))
cat(sprintf("      TDI: %.2f (%.2f) [fin2: -0.41 (3.42)]\n", mean(m_ctrl$TDI, na.rm=TRUE), sd(m_ctrl$TDI, na.rm=TRUE)))
cat(sprintf("      death: %d (%.1f%%) [fin2: 23016 (11.9%%)]\n", sum(m_ctrl$death == 1), mean(m_ctrl$death == 1)*100))

saveRDS(data2, file.path(OUT_DIR, "data", "data2_matched_217161.rds"))
cat("[1.2] Saved data2_matched_217161.rds (gitignored).\n")

# ------------------------------------------------------------------------------
# 3. Prepare Incident Disease Flags Exactly Like p2c4_description.R
# ------------------------------------------------------------------------------
dd <- data2
for (d in names(disease_rcols)) {
  dc <- paste0("date_", d)
  dd[[d]][!is.na(dd[[dc]]) & dd[[dc]] < dd$date_start] <- 0L
}

# Verify incident hypertension & death anchor vs fin2 Table 1
cat(sprintf("      hypertension (ctrl): %d (%.1f%%) [fin2: 56023 (29.0%%)]\n",
            sum(dd$hypertension[dd$T2DM == 0] == 1), mean(dd$hypertension[dd$T2DM == 0] == 1)*100))

# ------------------------------------------------------------------------------
# 4. Statistical Functions: Absolute SMD + 1:8 Matched-Stratum P Values
# ------------------------------------------------------------------------------
fmt_p <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.001) return("<0.001")
  sprintf("%.3f", p)
}

calc_smd_cont <- function(x, g) {
  x1 <- x[g == 1]; x0 <- x[g == 0]
  m1 <- mean(x1, na.rm = TRUE); m0 <- mean(x0, na.rm = TRUE)
  s1 <- sd(x1, na.rm = TRUE);   s0 <- sd(x0, na.rm = TRUE)
  abs(m1 - m0) / sqrt((s1^2 + s0^2) / 2)
}

calc_smd_bin <- function(x_bin, g) {
  p1 <- mean(x_bin[g == 1], na.rm = TRUE)
  p0 <- mean(x_bin[g == 0], na.rm = TRUE)
  denom <- sqrt((p1 * (1 - p1) + p0 * (1 - p0)) / 2)
  if (denom == 0) return(0)
  abs(p1 - p0) / denom
}

# Matched-stratum P for continuous variable: linear mixed-effects LRT (1 | case_id)
matched_p_cont <- function(df, var) {
  sub <- df[!is.na(df[[var]]), c(var, "T2DM", "case_id")]
  names(sub)[1] <- "y"
  # Check if within-stratum variance exists (e.g., age_start matched on year_birth)
  m1 <- suppressMessages(suppressWarnings(lmer(y ~ T2DM + (1 | case_id), data = sub, REML = FALSE)))
  m0 <- suppressMessages(suppressWarnings(lmer(y ~ 1    + (1 | case_id), data = sub, REML = FALSE)))
  an <- suppressMessages(anova(m0, m1))
  p_lrt <- an$`Pr(>Chisq)`[2]
  # Also compute unadjusted Welch t-test P for diagnostic sheet
  p_raw <- t.test(y ~ T2DM, data = sub)$p.value
  list(p_matched = p_lrt, p_unadj = p_raw)
}

# Matched-stratum P for binary / multi-category variable: conditional logistic LRT strata(case_id)
matched_p_cat <- function(df, var, is_binary = FALSE) {
  sub <- df[!is.na(df[[var]]), c(var, "T2DM", "case_id")]
  names(sub)[1] <- "x"
  if (!is_binary) sub$x <- factor(sub$x)
  fit <- suppressWarnings(clogit(T2DM ~ x + strata(case_id), data = sub))
  lrt_stat <- 2 * (fit$loglik[2] - fit$loglik[1])
  df_deg   <- length(coef(fit))
  p_lrt    <- pchisq(max(0, lrt_stat), df = df_deg, lower.tail = FALSE)
  p_raw    <- suppressWarnings(chisq.test(table(sub$x, sub$T2DM))$p.value)
  list(p_matched = p_lrt, p_unadj = p_raw)
}

# ------------------------------------------------------------------------------
# 5. Assemble Full Revised Table 1 (Exact Section Structure + Fixed Labels)
# ------------------------------------------------------------------------------
cat("[1.2] Computing SMD and Matched P across all Table 1 variables (this takes ~45s)...\n")
rows_t1 <- list()
rid <- 1L

add_section <- function(title) {
  rows_t1[[rid]] <<- data.frame(
    Characteristics = title, Total = "", T2DM = "", Matched_Controls = "",
    Absolute_SMD = "", Matched_P = "", Unadj_P_Check = "", Missing_n = "",
    Median_IQR_Note = "", stringsAsFactors = FALSE
  )
  rid <<- rid + 1L
}

add_cont_row <- function(var, label, add_median = FALSE) {
  x <- dd[[var]]; g <- dd$T2DM
  fmt_ms <- function(v) sprintf("%.2f (%.2f)", mean(v, na.rm = TRUE), sd(v, na.rm = TRUE))
  fmt_iqr <- function(v) {
    qs <- quantile(v, probs = c(0.25, 0.5, 0.75), na.rm = TRUE)
    sprintf("%.2f [%.2f–%.2f]", qs[2], qs[1], qs[3])
  }
  smd <- calc_smd_cont(x, g)
  mp  <- matched_p_cont(dd, var)
  med_note <- if (add_median) {
    sprintf("Total %s; T2DM %s; Controls %s",
            fmt_iqr(x), fmt_iqr(x[g == 1]), fmt_iqr(x[g == 0]))
  } else ""
  rows_t1[[rid]] <<- data.frame(
    Characteristics  = label,
    Total            = fmt_ms(x),
    T2DM             = fmt_ms(x[g == 1]),
    Matched_Controls = fmt_ms(x[g == 0]),
    Absolute_SMD     = sprintf("%.3f", smd),
    Matched_P        = fmt_p(mp$p_matched),
    Unadj_P_Check    = fmt_p(mp$p_unadj),
    Missing_n        = as.character(sum(is.na(x))),
    Median_IQR_Note  = med_note,
    stringsAsFactors = FALSE
  )
  rid <<- rid + 1L
}

add_bin_row <- function(var, label) {
  x <- dd[[var]]; g <- dd$T2DM
  fmt_np <- function(v) sprintf("%d (%.1f)", sum(v == 1, na.rm = TRUE), mean(v == 1, na.rm = TRUE) * 100)
  smd <- calc_smd_bin(as.numeric(x == 1), g)
  mp  <- matched_p_cat(dd, var, is_binary = TRUE)
  rows_t1[[rid]] <<- data.frame(
    Characteristics  = label,
    Total            = fmt_np(x),
    T2DM             = fmt_np(x[g == 1]),
    Matched_Controls = fmt_np(x[g == 0]),
    Absolute_SMD     = sprintf("%.3f", smd),
    Matched_P        = fmt_p(mp$p_matched),
    Unadj_P_Check    = fmt_p(mp$p_unadj),
    Missing_n        = as.character(sum(is.na(x))),
    Median_IQR_Note  = "",
    stringsAsFactors = FALSE
  )
  rid <<- rid + 1L
}

add_multicat_block <- function(var, header_label, level_map, include_missing_in_test = TRUE) {
  x_raw <- as.character(dd[[var]])
  g <- dd$T2DM
  # Matched P on full factor (matches p2c4_description.R which included 'missing' level when present)
  dd_tmp <- dd
  if (!include_missing_in_test) dd_tmp[[var]][x_raw == "missing"] <- NA
  mp <- matched_p_cat(dd_tmp, var, is_binary = FALSE)

  # Compute per-level binary SMDs & report max level SMD on header row (plus per-level on each sub-row!)
  lev_smds <- sapply(names(level_map), function(lv) calc_smd_bin(as.numeric(x_raw == lv), g))
  rows_t1[[rid]] <<- data.frame(
    Characteristics  = header_label,
    Total            = "",
    T2DM             = "",
    Matched_Controls = "",
    Absolute_SMD     = "",
    Matched_P        = fmt_p(mp$p_matched),
    Unadj_P_Check    = fmt_p(mp$p_unadj),
    Missing_n        = as.character(sum(x_raw == "missing" | is.na(x_raw))),
    Median_IQR_Note  = "",
    stringsAsFactors = FALSE
  )
  rid <<- rid + 1L

  for (lv in names(level_map)) {
    fmt_lv <- function(v) sprintf("%d (%.1f)", sum(v == lv, na.rm = TRUE), mean(v == lv, na.rm = TRUE) * 100)
    rows_t1[[rid]] <<- data.frame(
      Characteristics  = paste0("  ", level_map[[lv]]),
      Total            = fmt_lv(x_raw),
      T2DM             = fmt_lv(x_raw[g == 1]),
      Matched_Controls = fmt_lv(x_raw[g == 0]),
      Absolute_SMD     = sprintf("%.3f", lev_smds[[lv]]),
      Matched_P        = "",
      Unadj_P_Check    = "",
      Missing_n        = "",
      Median_IQR_Note  = "",
      stringsAsFactors = FALSE
    )
    rid <<- rid + 1L
  }
}

# Header N row
rows_t1[[rid]] <- data.frame(
  Characteristics = "Participants, n",
  Total = "217,161", T2DM = "24,129", Matched_Controls = "193,032",
  Absolute_SMD = "—", Matched_P = "—", Unadj_P_Check = "—", Missing_n = "0",
  Median_IQR_Note = "", stringsAsFactors = FALSE
); rid <- rid + 1L

# Follow-up & PRS
add_cont_row("year_follow", "Follow-up time, years, Mean (SD)", add_median = TRUE)
add_cont_row("PRS",         "PRS for T2DM, Mean (SD)")

# Demographic characteristics
add_section("Demographic characteristics")
add_cont_row("age_start",   "Age at baseline, years, Mean (SD)")
add_multicat_block("sex", "Sex, n (%)", c("Female" = "Female", "Male" = "Male"))
add_multicat_block("ethnicity", "Ethnicity, n (%)",
                   c("British" = "British", "Other white" = "Other white", "Non-white" = "Non-white"))
add_cont_row("TDI", "Townsend deprivation index (TDI), Mean (SD)")

# Lifestyle (with ALL old typos fixed: moderate, <=6h / 7-8h / >=9h)
add_section("Lifestyle")
add_multicat_block("smoking", "Smoking status, n (%)",
                   c("never" = "Never", "previous" = "Previous", "current" = "Current", "missing" = "Missing"))
add_multicat_block("alcohol", "Alcohol intake, n (%)",
                   c("never" = "Never", "moderate" = "Moderate", "severe" = "Severe", "missing" = "Missing"))
add_multicat_block("sleep_hour", "Sleep duration, n (%)",
                   c("1" = "≤6 hours", "2" = "7–8 hours", "3" = "≥9 hours", "missing" = "Missing"))

# Physical examination
add_section("Physical examination, Mean (SD)")
add_cont_row("BMI", "BMI (kg/m2)")
add_cont_row("WC",  "WC (cm)")
add_cont_row("WHR", "WHR")
add_cont_row("BFR", "BFR (%)")
add_cont_row("SBP", "SBP (mmHg)")
add_cont_row("DBP", "DBP (mmHg)")

# Blood biochemical examination (fixed 'ln crp ln' -> 'ln CRP (mg/L)')
add_section("Blood biochemical examination, Mean (SD)")
add_cont_row("TG",            "TG (mmol/L)")
add_cont_row("TC",            "TC (mmol/L)")
add_cont_row("HDL_C",         "HDL-C (mmol/L)")
add_cont_row("LDL_C",         "LDL-C (mmol/L)")
add_cont_row("TyG",           "TyG")
add_cont_row("glucose",       "Glucose (mmol/L)")
add_cont_row("albumin",       "Albumin (g/dL)")
add_cont_row("creatinine_ln", "ln(creatinine) (μmol/L)")
add_cont_row("crp_ln",        "ln(CRP) (mg/L)")
add_cont_row("lymphocyte",    "Lymphocyte (%)")
add_cont_row("AP",            "AP (U/L)")
add_cont_row("MCV",           "MCV (fL)")
add_cont_row("RDW",           "RDW (%)")
add_cont_row("WBC",           "WBC (1000/μL)")

# Follow-up outcomes: All-cause mortality & 37 incident MLTCs
add_section("Follow-up outcomes, n (%)")
add_bin_row("death", "All-cause death")

add_section("Neoplasms")
add_bin_row("cancer", "Cancer")

add_section("Diseases of the circulatory system")
add_bin_row("hypertension", "Hypertension")
add_bin_row("CHD",          "CHD")
add_bin_row("AF",           "AF")
add_bin_row("HF",           "HF")
add_bin_row("PVD",          "PVD")
add_bin_row("stroke",       "Stroke")
add_bin_row("TIA",          "TIA")

add_section("Diseases of the respiratory system")
add_bin_row("asthma",         "Asthma")
add_bin_row("COPD",           "COPD")
add_bin_row("bronchiectasis", "Bronchiectasis")
add_bin_row("sinusitis",      "Chronic sinusitis")

add_section("Diseases of the digestive system")
add_bin_row("dyspepsia",       "Dyspepsia")
add_bin_row("IBS",             "IBS")
add_bin_row("FID",             "FID")
add_bin_row("diverticulum",    "Diverticular disease")
add_bin_row("IBD",             "IBD")
add_bin_row("viral_hepatitis", "Viral hepatitis")
add_bin_row("CLD",             "CLD")

add_section("Diseases of the genitourinary system")
add_bin_row("CKD", "CKD")

add_section("Endocrine, nutritional and metabolic diseases")
add_bin_row("thyroid_disorders", "Thyroid disorders")

add_section("Diseases of the nervous system")
add_bin_row("epilepsy",           "Epilepsy")
add_bin_row("dementia",           "Dementia")
add_bin_row("PKD",                "PKD")
add_bin_row("migraine",           "Migraine")
add_bin_row("multiple_sclerosis", "Multiple sclerosis")

add_section("Mental and behavioural disorders")
add_bin_row("depression",          "Depression")
add_bin_row("anxiety",             "Anxiety")
add_bin_row("bipolar",             "Bipolar disorder")
add_bin_row("schizophrenia",       "Schizophrenia")
add_bin_row("learning_disability", "Learning disability")
add_bin_row("eating_disorders",    "Eating disorders")

add_section("Diseases of the musculoskeletal system and connective tissue")
add_bin_row("rheumatoid_arthritis", "Rheumatoid arthritis")

add_section("Diseases of the skin and subcutaneous tissue")
add_bin_row("dermatitis", "Dermatitis")

add_section("Diseases of the eye and adnexa")
add_bin_row("glaucoma",   "Glaucoma")
add_bin_row("low_vision", "Low vision")

add_section("Diseases of the ear and mastoid process")
add_bin_row("hearing_loss", "Hearing loss")

df_t1_diag <- bind_rows(rows_t1)
df_t1_pub  <- df_t1_diag[, c("Characteristics", "Total", "T2DM", "Matched_Controls", "Absolute_SMD", "Matched_P")]
names(df_t1_pub) <- c("Characteristics", "Total (n = 217,161)", "Individuals with T2DM (n = 24,129)",
                      "Matched controls (n = 193,032)", "Absolute SMD", "Matched P")

# Print key Table 1 summary rows for instant verification
cat("\n[1.2] Key Revised Table 1 Rows (SMD + Matched P):\n")
key_rows <- df_t1_diag[df_t1_diag$Characteristics %in% c(
  "Follow-up time, years, Mean (SD)", "PRS for T2DM, Mean (SD)",
  "Age at baseline, years, Mean (SD)", "  Female", "  British", "  Other white", "  Non-white",
  "Townsend deprivation index (TDI), Mean (SD)", "  Moderate", "  ≥9 hours",
  "All-cause death", "Hypertension", "CKD", "Cancer"
), c("Characteristics", "T2DM", "Matched_Controls", "Absolute_SMD", "Matched_P", "Unadj_P_Check")]
print(key_rows, row.names = FALSE)
cat("Follow-up Median [IQR]:", df_t1_diag$Median_IQR_Note[df_t1_diag$Characteristics == "Follow-up time, years, Mean (SD)"], "\n")

footnotes_t1 <- data.frame(
  Footnote = c(
    paste0("Continuous variables are presented as Mean (SD) and categorical variables as n (%). Follow-up time Median [IQR]: ",
           df_t1_diag$Median_IQR_Note[df_t1_diag$Characteristics == "Follow-up time, years, Mean (SD)"], "."),
    sprintf("Absolute standardized mean difference (Absolute SMD) compares Individuals with T2DM vs Matched controls; SMD < 0.10 indicates good covariate balance. Residual imbalance in ethnicity (British SMD = %s, Other white SMD = %s, Non-white SMD = %s) reflects matching on a composite propensity score (sex + ethnicity + TDI) within exact birth-year strata rather than exact ethnicity matching, and ethnicity was further adjusted for in all multivariable outcome models.",
            df_t1_diag$Absolute_SMD[df_t1_diag$Characteristics == "  British"],
            df_t1_diag$Absolute_SMD[df_t1_diag$Characteristics == "  Other white"],
            df_t1_diag$Absolute_SMD[df_t1_diag$Characteristics == "  Non-white"]),
    "Matched P values explicitly account for the 1:8 matched strata (case_id): linear mixed-effects likelihood-ratio tests with a random intercept per matched set for continuous variables, and stratified conditional logistic regression likelihood-ratio tests for binary and multi-category variables.",
    "Corrections from original draft: 'classrate' corrected to 'Moderate'; follow-up duration explicitly labeled Mean (SD) with Median [IQR] reported in footnote; sleep duration categories corrected to ≤6 hours / 7–8 hours / ≥9 hours (matching underlying UKB coding); 'ln crp ln' corrected to 'ln(CRP) (mg/L)'."
  ),
  stringsAsFactors = FALSE
)

wb <- createWorkbook()
addWorksheet(wb, "Table_1_Publication")
writeData(wb, "Table_1_Publication", df_t1_pub)
addWorksheet(wb, "Table_1_Full_Diagnostics")
writeData(wb, "Table_1_Full_Diagnostics", df_t1_diag)
addWorksheet(wb, "Footnotes")
writeData(wb, "Footnotes", footnotes_t1)
saveWorkbook(wb, file.path(OUT_DIR, "tables", "Table_1_revised_SMD_matchedP.xlsx"), overwrite = TRUE)

cat(">>> TASK 1.2 PASS: Revised Table 1 (SMD + 1:8 Matched P) exported cleanly! <<<\n")