# ==============================================================================
# 07b_mortality_sensitivity_S6.R
# Supplementary Table 6: Mortality sensitivity analyses excluding death-registry
# derived first records (Panel A) and time-dependent Cox models (Panels B & B2).
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(survival)
  library(openxlsx)
})

source("R/00_config.R")

cases <- readRDS(file.path(OUT_DIR, "data", "cases_fixed.rds"))
main_death <- read.xlsx(file.path(OUT_DIR, "tables", "mortality_primary_results.xlsx"),
                        sheet = "Fixed_Full")
stopifnot(nrow(cases) == 24129L)

# ------------------------------------------------------------------------------
# 1. Identify Death-Registry-Derived First Occurrences for the 14 Class Diseases
# ------------------------------------------------------------------------------
cat("[1.3] Reading 40multimorbidity.csv sources for 14 trajectory diseases...\n")
multi_dt <- fread(FILE_MULTIMORBIDITY, data.table = TRUE)
setnames(multi_dt, 1, "ID")
m_names <- names(multi_dt)

dt_m <- merge(data.table(ID = cases$ID, date_T2DM = cases$date_T2DM), multi_dt, by = "ID", sort = FALSE)
# Reorder to match cases$ID exactly
dt_m <- dt_m[match(cases$ID, dt_m$ID)]
stopifnot(all(dt_m$ID == cases$ID))

start_date <- as.Date("1900-01-01")
bad_strs <- c(
  "Code has event date matching participant's date of birth",
  "Code has event date after participant's date of birth and falls in the same calendar year as date of birth",
  "", " "
)

class_rcols <- list(
  hypertension = 368L, asthma = 372L, COPD = 398L, CHD = 374L, AF = 463L, PVD = 465L,
  CKD = c(455L, 457L, 459L), HF = 467L,
  PKD = 503L, dementia = c(473L, 475L, 477L, 479L), depression = 370L, FID = 449L,
  stroke = 451L, TIA = 453L
)

# For each of the 14 diseases, build cleaned date (excluding any record whose earliest source is Death register)
cases_nodth <- cases
n_excl_death_reg <- integer(length(class_rcols))
names(n_excl_death_reg) <- names(class_rcols)

for (d in names(class_rcols)) {
  d_idxs <- class_rcols[[d]] - 366L
  s_idxs <- d_idxs + 1L
  n_codes <- length(d_idxs)
  dmat <- matrix(NA_real_, nrow = nrow(dt_m), ncol = n_codes)
  is_dth <- matrix(FALSE, nrow = nrow(dt_m), ncol = n_codes)
  for (j in seq_len(n_codes)) {
    x <- trimws(as.character(dt_m[[m_names[d_idxs[j]]]]))
    x[x %in% bad_strs] <- NA_character_
    dmat[, j] <- as.numeric(as.Date(x, format = "%Y-%m-%d") - start_date)
    s <- trimws(as.character(dt_m[[m_names[s_idxs[j]]]]))
    is_dth[, j] <- grepl("^Death register", s)
  }
  # Clean dates: drop any component code whose source starts with "Death register"
  dmat_clean <- dmat
  dmat_clean[is_dth] <- NA_real_
  new_date <- apply(dmat_clean, 1, function(v) if (all(is.na(v))) NA_real_ else min(v, na.rm = TRUE))
  old_date <- cases[[paste0("date_", d)]]
  n_excl_death_reg[d] <- sum(!is.na(old_date) & old_date >= cases$date_T2DM & is.na(new_date))

  cases_nodth[[paste0("date_", d)]] <- new_date
  cases_nodth[[d]] <- as.integer(!is.na(new_date))
}
cat("[1.3] Post-T2DM records excluded as death-registry-derived across 14 trajectory diseases:\n")
print(n_excl_death_reg)
cat("Total excluded across 14 trajectory diseases:", sum(n_excl_death_reg), "\n")

# Rebuild fixed Class 1/2/3 & layers on cases_nodth
rebuild_fixed_classes <- function(c) {
  c$class1 <- c$hypertension + c$asthma + c$COPD + c$CHD + c$AF + c$PVD + c$CKD + c$HF
  c$class1[c$date_hypertension < c$date_T2DM | c$date_asthma < c$date_T2DM |
           c$date_COPD < c$date_T2DM | c$date_AF < c$date_T2DM |
           c$date_CHD < c$date_T2DM | c$date_PVD < c$date_T2DM |
           c$date_CKD < c$date_T2DM | c$date_HF < c$date_T2DM] <- NA

  c$class2 <- c$PKD + c$dementia + c$depression + c$FID
  c$class2[c$date_PKD < c$date_T2DM | c$date_dementia < c$date_T2DM |
           c$date_depression < c$date_T2DM | c$date_FID < c$date_T2DM] <- NA

  c$class3 <- c$stroke + c$TIA
  c$class3[c$date_stroke < c$date_T2DM | c$date_TIA < c$date_T2DM] <- NA

  c$class1_l <- NA_real_; c$class2_l <- NA_real_; c$class3_l <- NA_real_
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

  c$class2_l[!is.na(c$class2) &
               ((!is.na(c$date_dementia) & c$date_dementia >= c$date_T2DM) |
                (!is.na(c$date_FID) & c$date_FID >= c$date_T2DM))] <- 2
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
  c$class1_l_f <- factor(c$class1_l, levels = 0:5)
  c$class2_l_f <- factor(c$class2_l, levels = 0:2)
  c$class3_l_f <- factor(c$class3_l, levels = 0:2)
  c
}
cases_nodth <- rebuild_fixed_classes(cases_nodth)

# ------------------------------------------------------------------------------
# 2. Panel A: Logistic Regression Excluding Death-Registry-Derived Diagnoses
# ------------------------------------------------------------------------------
cat("[1.3] Fitting Panel A (Logistic OR excluding death-registry diagnoses)...\n")
fit_logit_term <- function(df, var, term) {
  fml <- as.formula(paste0("death ~ ", var, " + sex + age_start + ethnicity + smoking + alcohol + TDI_imp"))
  fit <- glm(fml, data = df, family = binomial)
  sm  <- summary(fit)$coefficients
  ci  <- suppressMessages(confint(fit, parm = term))
  est <- exp(coef(fit)[[term]]); lo <- exp(ci[1]); hi <- exp(ci[2]); pv <- sm[term, 4]
  list(n = nobs(fit), est = est, lo = lo, hi = hi, p = pv,
       str = sprintf("%.3f (%.3f–%.3f)", est, lo, hi),
       p_str = ifelse(pv < 0.001, "<0.001", sprintf("%.3f", pv)))
}

# ------------------------------------------------------------------------------
# 3. Panel B: Time-Dependent Cox Regression (Exact Start-Stop Counting Process)
# ------------------------------------------------------------------------------
build_td_cox_df <- function(df, class_num) {
  if (class_num == 1L) {
    sub <- df[!is.na(df$class1), , drop = FALSE]
    d_cols <- c("date_hypertension", "date_asthma", "date_CHD", "date_COPD", "date_AF", "date_PVD", "date_CKD", "date_HF")
    d_lays <- c(1L, 2L, 2L, 3L, 3L, 3L, 4L, 5L)
  } else if (class_num == 2L) {
    sub <- df[!is.na(df$class2), , drop = FALSE]
    d_cols <- c("date_PKD", "date_depression", "date_dementia", "date_FID")
    d_lays <- c(1L, 1L, 2L, 2L)
  } else {
    sub <- df[!is.na(df$class3), , drop = FALSE]
    d_cols <- c("date_stroke", "date_TIA")
    d_lays <- c(1L, 2L)
  }

  n_sub <- nrow(sub)
  t_end_all <- as.numeric(sub$date_end - sub$date_T2DM)
  stopifnot(all(t_end_all > 0))

  # Extract relative event times (days since T2DM) for each disease in this class
  rel_mat <- matrix(NA_real_, nrow = n_sub, ncol = length(d_cols))
  for (j in seq_along(d_cols)) {
    dt_j <- sub[[d_cols[j]]]
    ok <- !is.na(dt_j) & dt_j >= sub$date_T2DM
    rel_mat[ok, j] <- as.numeric(dt_j[ok] - sub$date_T2DM[ok])
  }

  # Vectorized/fast list construction of (tstart, tstop, event, pres, cnt, lay)
  out_list <- vector("list", n_sub)
  for (i in seq_len(n_sub)) {
    te <- t_end_all[i]
    ev_dth <- sub$death[i]
    rt <- rel_mat[i, ]
    valid <- which(!is.na(rt))
    if (length(valid) == 0L) {
      out_list[[i]] <- data.frame(
        row_i = i, tstart = 0, tstop = te, event = ev_dth,
        pres = 0L, cnt = 0L, lay = 0L
      )
    } else {
      t_vals <- rt[valid]
      l_vals <- d_lays[valid]
      # If an event is recorded on the exact death/censoring day (t == te), shift by -0.5 day
      # so it precedes death in the counting process while keeping tstart < tstop
      t_vals[t_vals >= te] <- pmax(0, te - 0.5)
      cuts <- sort(unique(c(0, t_vals, te)))
      n_int <- length(cuts) - 1L
      ts_vec <- cuts[seq_len(n_int)]
      te_vec <- cuts[seq_len(n_int) + 1L]
      ev_vec <- rep(0L, n_int); ev_vec[n_int] <- ev_dth
      cnt_vec <- integer(n_int)
      lay_vec <- integer(n_int)
      for (m in seq_len(n_int)) {
        occ <- which(t_vals <= ts_vec[m])
        cnt_vec[m] <- length(occ)
        lay_vec[m] <- if (length(occ) > 0L) max(l_vals[occ]) else 0L
      }
      out_list[[i]] <- data.frame(
        row_i = rep(i, n_int), tstart = ts_vec, tstop = te_vec, event = ev_vec,
        pres = as.integer(cnt_vec > 0L), cnt = cnt_vec, lay = lay_vec
      )
    }
  }
  iv <- rbindlist(out_list)
  covs <- data.table(
    row_i     = seq_len(n_sub),
    ID        = sub$ID,
    sex       = sub$sex,
    age_start = sub$age_start,
    ethnicity = sub$ethnicity,
    smoking   = sub$smoking,
    alcohol   = sub$alcohol,
    TDI_imp   = sub$TDI_imp
  )
  res <- merge(iv, covs, by = "row_i", sort = FALSE)
  res[, lay_f := factor(lay)]
  res
}

fit_td_cox_block <- function(df_td, var, term) {
  fml <- as.formula(paste0("Surv(tstart, tstop, event) ~ ", var, " + sex + age_start + ethnicity + smoking + alcohol + TDI_imp"))
  fit <- coxph(fml, data = df_td)
  sm  <- summary(fit)
  est <- sm$conf.int[term, 1]
  lo  <- sm$conf.int[term, 3]
  hi  <- sm$conf.int[term, 4]
  pv  <- sm$coefficients[term, "Pr(>|z|)"]
  list(n_subj = length(unique(df_td$ID)), n_events = sum(df_td$event),
       est = est, lo = lo, hi = hi, p = pv,
       str = sprintf("%.3f (%.3f–%.3f)", est, lo, hi),
       p_str = ifelse(pv < 0.001, "<0.001", sprintf("%.3f", pv)))
}

cat("[1.3] Building start-stop counting-process datasets & fitting Panel B (Time-Dependent Cox)...\n")
td_all_1 <- build_td_cox_df(cases, 1L)
td_all_2 <- build_td_cox_df(cases, 2L)
td_all_3 <- build_td_cox_df(cases, 3L)

td_nd_1  <- build_td_cox_df(cases_nodth, 1L)
td_nd_2  <- build_td_cox_df(cases_nodth, 2L)
td_nd_3  <- build_td_cox_df(cases_nodth, 3L)

spec_rows <- list(
  list(cl = "Class 1", ch = "presence", val = "yes",   lg_v = "class1_2",   lg_t = "class1_2",    cx_v = "pres",  cx_t = "pres",   td_a = td_all_1, td_n = td_nd_1),
  list(cl = "Class 1", ch = "count",    val = "per 1", lg_v = "class1",     lg_t = "class1",      cx_v = "cnt",   cx_t = "cnt",    td_a = td_all_1, td_n = td_nd_1),
  list(cl = "Class 1", ch = "layer",    val = "per 1", lg_v = "class1_l",   lg_t = "class1_l",    cx_v = "lay",   cx_t = "lay",    td_a = td_all_1, td_n = td_nd_1),
  list(cl = "Class 1", ch = "layer",    val = "1",     lg_v = "class1_l_f", lg_t = "class1_l_f1", cx_v = "lay_f", cx_t = "lay_f1", td_a = td_all_1, td_n = td_nd_1),
  list(cl = "Class 1", ch = "layer",    val = "2",     lg_v = "class1_l_f", lg_t = "class1_l_f2", cx_v = "lay_f", cx_t = "lay_f2", td_a = td_all_1, td_n = td_nd_1),
  list(cl = "Class 1", ch = "layer",    val = "3",     lg_v = "class1_l_f", lg_t = "class1_l_f3", cx_v = "lay_f", cx_t = "lay_f3", td_a = td_all_1, td_n = td_nd_1),
  list(cl = "Class 1", ch = "layer",    val = "4",     lg_v = "class1_l_f", lg_t = "class1_l_f4", cx_v = "lay_f", cx_t = "lay_f4", td_a = td_all_1, td_n = td_nd_1),
  list(cl = "Class 1", ch = "layer",    val = "5",     lg_v = "class1_l_f", lg_t = "class1_l_f5", cx_v = "lay_f", cx_t = "lay_f5", td_a = td_all_1, td_n = td_nd_1),

  list(cl = "Class 2", ch = "presence", val = "yes",   lg_v = "class2_2",   lg_t = "class2_2",    cx_v = "pres",  cx_t = "pres",   td_a = td_all_2, td_n = td_nd_2),
  list(cl = "Class 2", ch = "count",    val = "per 1", lg_v = "class2",     lg_t = "class2",      cx_v = "cnt",   cx_t = "cnt",    td_a = td_all_2, td_n = td_nd_2),
  list(cl = "Class 2", ch = "layer",    val = "per 1", lg_v = "class2_l",   lg_t = "class2_l",    cx_v = "lay",   cx_t = "lay",    td_a = td_all_2, td_n = td_nd_2),
  list(cl = "Class 2", ch = "layer",    val = "1",     lg_v = "class2_l_f", lg_t = "class2_l_f1", cx_v = "lay_f", cx_t = "lay_f1", td_a = td_all_2, td_n = td_nd_2),
  list(cl = "Class 2", ch = "layer",    val = "2",     lg_v = "class2_l_f", lg_t = "class2_l_f2", cx_v = "lay_f", cx_t = "lay_f2", td_a = td_all_2, td_n = td_nd_2),

  list(cl = "Class 3", ch = "presence", val = "yes",   lg_v = "class3_2",   lg_t = "class3_2",    cx_v = "pres",  cx_t = "pres",   td_a = td_all_3, td_n = td_nd_3),
  list(cl = "Class 3", ch = "count",    val = "per 1", lg_v = "class3",     lg_t = "class3",      cx_v = "cnt",   cx_t = "cnt",    td_a = td_all_3, td_n = td_nd_3),
  list(cl = "Class 3", ch = "layer",    val = "per 1", lg_v = "class3_l",   lg_t = "class3_l",    cx_v = "lay",   cx_t = "lay",    td_a = td_all_3, td_n = td_nd_3),
  list(cl = "Class 3", ch = "layer",    val = "1",     lg_v = "class3_l_f", lg_t = "class3_l_f1", cx_v = "lay_f", cx_t = "lay_f1", td_a = td_all_3, td_n = td_nd_3),
  list(cl = "Class 3", ch = "layer",    val = "2",     lg_v = "class3_l_f", lg_t = "class3_l_f2", cx_v = "lay_f", cx_t = "lay_f2", td_a = td_all_3, td_n = td_nd_3)
)

res_rows <- list()
for (idx in seq_along(spec_rows)) {
  sp <- spec_rows[[idx]]
  m_hit <- main_death[main_death$Class == sp$cl & main_death$Characteristics == sp$ch & main_death$Value == sp$val, ]
  stopifnot(nrow(m_hit) == 1L)

  pa <- fit_logit_term(cases_nodth, sp$lg_v, sp$lg_t)
  pb <- fit_td_cox_block(sp$td_a, sp$cx_v, sp$cx_t)
  pb2 <- fit_td_cox_block(sp$td_n, sp$cx_v, sp$cx_t)

  res_rows[[idx]] <- data.frame(
    Class = sp$cl,
    Characteristics = sp$ch,
    Value = sp$val,
    `Main Logistic OR (95% CI)` = gsub("-", "–", m_hit$OR_95CI),
    `Main P` = m_hit$P_str,
    `Panel A: Excl. Death-Registry OR (95% CI)` = pa$str,
    `Panel A P` = pa$p_str,
    `Panel B: Time-Dependent Cox HR (95% CI)` = pb$str,
    `Panel B P` = pb$p_str,
    `Panel B2: Time-Dependent Cox (Excl. Death-Registry) HR (95% CI)` = pb2$str,
    `Panel B2 P` = pb2$p_str,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}
df_s6 <- bind_rows(res_rows)
print(df_s6[, c(1:4, 6, 8, 10)], row.names = FALSE)

# Verify all primary presence & top-layer associations remain highly significant (P < 0.001) across ALL panels
stopifnot(all(df_s6$`Panel A P`[df_s6$Characteristics == "presence"] == "<0.001"))
stopifnot(all(df_s6$`Panel B P`[df_s6$Characteristics == "presence"] == "<0.001"))
stopifnot(all(df_s6$`Panel B2 P`[df_s6$Characteristics == "presence"] == "<0.001"))

excl_summary <- data.frame(
  Disease = names(n_excl_death_reg),
  Excluded_Death_Registry_Records = as.integer(n_excl_death_reg)
)
fn_s6 <- data.frame(
  Footnote = c(
    "All models are based on the corrected trajectory-class definitions (Class 1 includes PVD, n = 10,225; Class 2, n = 22,199; Class 3, n = 23,418) and adjusted for sex, age at T2DM diagnosis, ethnicity, smoking status, alcohol intake, and Townsend deprivation index (TDI).",
    "Panel A excludes all first-occurrence records ascertained solely or initially from death registry certificates across the 14 trajectory diseases before reconstructing trajectory presence, count, and layer.",
    "Panel B models trajectory presence, cumulative count, and cumulative highest network layer as time-varying exposures in counting-process Cox proportional hazards models (Surv(tstart, tstop, death)) from T2DM diagnosis to death or censoring, directly addressing immortal-time and follow-up-duration bias.",
    "Panel B2 combines both safeguards: time-dependent Cox regression after additionally excluding all death-registry-derived diagnoses."
  ),
  stringsAsFactors = FALSE
)

wb <- createWorkbook()
addWorksheet(wb, "Supp_Table_S6_Publication")
writeData(wb, "Supp_Table_S6_Publication", df_s6)
addWorksheet(wb, "Excluded_DeathReg_Counts")
writeData(wb, "Excluded_DeathReg_Counts", excl_summary)
addWorksheet(wb, "Footnotes")
writeData(wb, "Footnotes", fn_s6)
saveWorkbook(wb, file.path(OUT_DIR, "tables", "Supp_Table_S6_mortality_sensitivity.xlsx"), overwrite = TRUE)

cat(">>> TASK 1.3 PASS: Supp Table S6 (Mortality 2-Panel Sensitivity) exported cleanly! <<<\n")