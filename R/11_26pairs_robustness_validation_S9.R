# ==============================================================================
# 11_26pairs_robustness_validation_S9.R
# Supplementary Table 9: Robustness validation of all 26 core directed MLTC
# pairs using two-sided exact binomial tests, full-cohort time-dependent Cox
# models (retaining reverse-order participants), and 500-iteration patient-level
# bootstrapping.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(survival)
  library(openxlsx)
})

if (!exists("OUT_DIR")) source("R/00_config.R")
cases <- readRDS(file.path(OUT_DIR, "data", "cases_fixed.rds"))
stopifnot(nrow(cases) == 24129L)

# Exact 26 core temporal pairs from Supp Table 2 (verified directly from Fin1 Supplementary)
pairs_26 <- data.frame(
  Row_ST2 = c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 16, 17, 18, 19, 20, 21, 23, 26, 27, 29, 30, 32, 35),
  D1 = c("AF", "stroke", "CHD", "PKD", "asthma", "hypertension", "hypertension", "CHD",
         "hypertension", "PVD", "CKD", "CHD", "hypertension", "hypertension", "COPD",
         "depression", "AF", "hypertension", "hypertension", "CHD", "CHD", "FID",
         "COPD", "CKD", "COPD", "depression"),
  D2 = c("HF", "TIA", "HF", "dementia", "COPD", "HF", "CHD", "PVD",
         "CKD", "HF", "HF", "AF", "AF", "PVD", "HF",
         "dementia", "CKD", "asthma", "COPD", "COPD", "CKD", "dementia",
         "AF", "FID", "FID", "FID"),
  Orig_Prop = c(0.67, 0.63, 0.69, 0.60, 0.66, 0.87, 0.74, 0.66,
                0.84, 0.61, 0.54, 0.62, 0.85, 0.82, 0.59,
                0.79, 0.53, 0.65, 0.79, 0.59, 0.63, 0.62,
                0.55, 0.63, 0.63, 0.62),
  Orig_OR95CI = c("5.384 (4.735–6.122)", "4.703 (3.255–6.793)", "4.238 (3.764–4.772)",
                  "3.512 (2.347–5.256)", "3.020 (2.429–3.756)", "2.856 (2.315–3.524)",
                  "2.527 (2.230–2.863)", "2.493 (2.113–2.942)", "2.472 (2.125–2.874)",
                  "2.110 (1.789–2.489)", "2.102 (1.874–2.358)", "2.066 (1.871–2.283)",
                  "2.005 (1.686–2.383)", "1.950 (1.491–2.550)", "1.861 (1.609–2.152)",
                  "1.554 (1.239–1.951)", "1.545 (1.394–1.711)", "1.537 (1.226–1.926)",
                  "1.507 (1.213–1.873)", "1.373 (1.189–1.585)", "1.322 (1.212–1.443)",
                  "1.319 (1.089–1.598)", "1.259 (1.095–1.449)", "1.240 (1.104–1.394)",
                  "1.207 (1.036–1.406)", "1.196 (1.033–1.385)"),
  stringsAsFactors = FALSE
)
stopifnot(nrow(pairs_26) == 26L)

fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "E", digits = 2), sprintf("%.3f", p))

cat("[1.5] Running 26-pair robustness validation (exact binomial + full-cohort TD-Cox + 500x bootstrap)...\n")
set.seed(2026)
B <- 500L

rows_s9 <- list()
for (k in seq_len(nrow(pairs_26))) {
  d1 <- pairs_26$D1[k]
  d2 <- pairs_26$D2[k]
  dc1 <- paste0("date_", d1)
  dc2 <- paste0("date_", d2)

  # Eligible T2DM cohort: free of both D1 and D2 prior to T2DM diagnosis (same risk set as p2c6/p2c7,
  # EXCEPT we do NOT drop reverse-order D2 < D1 patients in time-dependent Cox!)
  sub <- cases[(is.na(cases[[dc1]]) | cases[[dc1]] >= cases$date_T2DM) &
               (is.na(cases[[dc2]]) | cases[[dc2]] >= cases$date_T2DM), , drop = FALSE]
  n_elig <- nrow(sub)

  t1 <- sub[[dc1]]
  t2 <- sub[[dc2]]
  t0 <- sub$date_T2DM
  te <- sub$date_end

  both <- !is.na(t1) & !is.na(t2)
  is_12 <- both & (t1 < t2)
  is_21 <- both & (t2 < t1)
  is_eq <- both & (t1 == t2)

  n_12 <- sum(is_12)
  n_21 <- sum(is_21)
  n_eq <- sum(is_eq)
  n_ord <- n_12 + n_21
  prop_12 <- n_12 / n_ord

  # Two-sided exact binomial test
  bt <- binom.test(n_12, n_ord, p = 0.5, alternative = "two.sided")
  p_binom <- bt$p.value

  # Full-cohort time-dependent Cox: Surv(tstart, tstop, event_D2) ~ D1_t + covariates
  # D1_t becomes 1 strictly AFTER date_D1 (so same-day D1==D2 does NOT count as D1 preceding D2,
  # and reverse-order D2 < D1 contributes unexposed time & event at D1_t = 0!)
  rel_end <- as.numeric(te - t0)
  rel_1   <- ifelse(!is.na(t1), as.numeric(t1 - t0), Inf)
  rel_2   <- ifelse(!is.na(t2), as.numeric(t2 - t0), Inf)
  ev_2    <- as.integer(!is.na(t2))
  # Censoring / event stop time for D2 outcome (handle t2 == t0 by 0.5 day)
  stop_2  <- ifelse(ev_2 == 1L, pmax(0.5, rel_2), pmax(0.5, rel_end))

  # Split only patients where D1 occurs strictly before stop_2 (rel_1 < stop_2)
  # If rel_1 == 0 (same day as T2DM) and stop_2 > 0, entire interval is exposed (D1_t = 1) unless rel_1 == rel_2
  # Strict temporal precedence: exposed on (rel_1, stop_2] when rel_1 < stop_2 (and if same-day D1==D2, unexposed!)
  has_split <- (!is.na(t1)) & (rel_1 < stop_2) & !(ev_2 == 1L & rel_1 == rel_2)

  # Build fast counting-process table
  # Case A: never exposed before stop_2 (1 row: [0, stop_2], D1_t = 0, event = ev_2)
  idx_A <- which(!has_split)
  # Case B1: rel_1 == 0 & has_split (1 row: [0, stop_2], D1_t = 1, event = ev_2)
  idx_B1 <- which(has_split & rel_1 == 0)
  # Case B2: 0 < rel_1 < stop_2 (2 rows: [0, rel_1] D1_t=0 ev=0; [rel_1, stop_2] D1_t=1 ev=ev_2)
  idx_B2 <- which(has_split & rel_1 > 0)

  dt_iv <- rbindlist(list(
    data.table(i = idx_A,  tstart = 0,          tstop = stop_2[idx_A],  event = ev_2[idx_A],  D1_t = 0L),
    data.table(i = idx_B1, tstart = 0,          tstop = stop_2[idx_B1], event = ev_2[idx_B1], D1_t = 1L),
    data.table(i = idx_B2, tstart = 0,          tstop = rel_1[idx_B2],  event = 0L,           D1_t = 0L),
    data.table(i = idx_B2, tstart = rel_1[idx_B2], tstop = stop_2[idx_B2], event = ev_2[idx_B2], D1_t = 1L)
  ))
  cov_dt <- data.table(
    i = seq_len(n_elig),
    sex = sub$sex, age_start = sub$age_start, ethnicity = sub$ethnicity,
    smoking = sub$smoking, alcohol = sub$alcohol, TDI_imp = sub$TDI_imp
  )
  dt_cox <- merge(dt_iv, cov_dt, by = "i", sort = FALSE)
  fit_c <- coxph(Surv(tstart, tstop, event) ~ D1_t + sex + age_start + ethnicity + smoking + alcohol + TDI_imp,
                 data = dt_cox)
  sm_c  <- summary(fit_c)
  hr    <- sm_c$conf.int["D1_t", 1]
  hr_lo <- sm_c$conf.int["D1_t", 3]
  hr_hi <- sm_c$conf.int["D1_t", 4]
  p_cox <- sm_c$coefficients["D1_t", "Pr(>|z|)"]

  # 500-iteration patient-level nonparametric bootstrap (vectorized exact person-time & direction!)
  py0 <- ifelse(!has_split, stop_2, ifelse(rel_1 == 0, 0, rel_1)) / 365.25
  py1 <- ifelse(!has_split, 0,      ifelse(rel_1 == 0, stop_2, stop_2 - rel_1)) / 365.25
  ev0 <- as.numeric(ev_2 == 1L & !has_split)
  ev1 <- as.numeric(ev_2 == 1L &  has_split)

  # Precompute matrix [n_elig x 6] and sample multinomial weights (500 x n_elig)
  # Even faster & zero memory overhead: loop 500 times with tabulate(sample.int(n_elig, n_elig, replace=TRUE), n_elig)
  b_dir_ok  <- logical(B)
  b_bin_sig <- logical(B)
  b_irr_sig <- logical(B)
  d12_num <- as.numeric(is_12)
  d21_num <- as.numeric(is_21)

  for (b in seq_len(B)) {
    w <- tabulate(sample.int(n_elig, n_elig, replace = TRUE), nbins = n_elig)
    c12 <- sum(w * d12_num)
    c21 <- sum(w * d21_num)
    b_dir_ok[b] <- (c12 > c21)
    # Normal-approx or exact two-sided binomial p < 0.05 (use exact binom.test when c12+c21 < 2000, else exact!)
    tot_b <- c12 + c21
    p_b <- if (tot_b > 0) binom.test(c12, tot_b, p = 0.5, alternative = "two.sided")$p.value else 1
    b_bin_sig[b] <- (c12 > c21) && (p_b < 0.05)

    # Exact person-time incidence rate ratio test: log(IRR) = log((E1/PY1)/(E0/PY0)), SE = sqrt(1/E1 + 1/E0)
    E1 <- sum(w * ev1); P1 <- sum(w * py1)
    E0 <- sum(w * ev0); P0 <- sum(w * py0)
    if (E1 > 0 && E0 > 0 && P1 > 0 && P0 > 0) {
      lirr <- log((E1 / P1) / (E0 / P0))
      se_l <- sqrt(1 / E1 + 1 / E0)
      p_ir <- 2 * pnorm(abs(lirr / se_l), lower.tail = FALSE)
      b_irr_sig[b] <- (lirr > 0) && (p_ir < 0.05)
    }
  }

  rows_s9[[k]] <- data.frame(
    SuppTable2_Row = pairs_26$Row_ST2[k],
    Pair = paste0(d1, " → ", d2),
    D1 = d1, D2 = d2,
    Eligible_N = n_elig,
    Orig_Prop = sprintf("%.2f", pairs_26$Orig_Prop[k]),
    Orig_Cond_OR = pairs_26$Orig_OR95CI[k],
    n_D1_before_D2 = n_12,
    n_D2_before_D1 = n_21,
    n_Same_Day = n_eq,
    Recalc_Prop = sprintf("%.3f", prop_12),
    P_binom_raw = p_binom,
    Cox_HR = hr, Cox_Lo = hr_lo, Cox_Hi = hr_hi,
    `Full-Cohort TD-Cox HR (95% CI)` = sprintf("%.3f (%.3f–%.3f)", hr, hr_lo, hr_hi),
    P_cox_raw = p_cox,
    `Bootstrap 500x Direction Consistency (%)` = sprintf("%.1f%%", mean(b_dir_ok) * 100),
    `Bootstrap 500x Two-Sided Binom Sig (%)`   = sprintf("%.1f%%", mean(b_bin_sig) * 100),
    `Bootstrap 500x Person-Time IRR Sig (%)`   = sprintf("%.1f%%", mean(b_irr_sig) * 100),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

df_s9 <- bind_rows(rows_s9)
df_s9$P_binom_FDR_raw <- p.adjust(df_s9$P_binom_raw, method = "BH")
df_s9$P_cox_FDR_raw   <- p.adjust(df_s9$P_cox_raw,   method = "BH")
df_s9$`Two-Sided Exact Binom P_FDR` <- fmt_p(df_s9$P_binom_FDR_raw)
df_s9$`Full-Cohort TD-Cox P_FDR`    <- fmt_p(df_s9$P_cox_FDR_raw)

pub_cols_s9 <- c(
  "Pair", "Orig_Prop", "Orig_Cond_OR",
  "n_D1_before_D2", "n_D2_before_D1", "n_Same_Day",
  "Two-Sided Exact Binom P_FDR",
  "Full-Cohort TD-Cox HR (95% CI)", "Full-Cohort TD-Cox P_FDR",
  "Bootstrap 500x Direction Consistency (%)",
  "Bootstrap 500x Two-Sided Binom Sig (%)",
  "Bootstrap 500x Person-Time IRR Sig (%)"
)
df_s9_pub <- df_s9[, pub_cols_s9]
names(df_s9_pub)[1:6] <- c("D1 → D2", "Orig. Prop", "Orig. Conditional OR (95% CI)",
                           "n(D1 < D2)", "n(D2 < D1)", "Same-day n")

cat("\n[1.5] Supp Table S9 Summary (26 Core Temporal Pairs):\n")
print(df_s9_pub[, c("D1 → D2", "Same-day n", "Two-Sided Exact Binom P_FDR",
                    "Full-Cohort TD-Cox HR (95% CI)", "Full-Cohort TD-Cox P_FDR",
                    "Bootstrap 500x Direction Consistency (%)")], row.names = FALSE)
cat(sprintf("Summary: Two-sided Binom FDR<0.05 = %d/26 | Full-Cohort TD-Cox HR>1 & FDR<0.05 = %d/26\n",
            sum(df_s9$P_binom_FDR_raw < 0.05), sum(df_s9$Cox_HR > 1 & df_s9$P_cox_FDR_raw < 0.05)))

fn_s9 <- data.frame(
  Footnote = c(
    "Robustness validation of all 26 core directed disease pairs forming Figure 1 among the 24,129 individuals with T2DM.",
    "Two-sided exact binomial test evaluates H0: P(D1 < D2) = 0.50 among patients with strictly ordered post-T2DM records (excluding same-day diagnoses), with Benjamini-Hochberg FDR adjustment across the 26 core pairs.",
    "Full-cohort time-dependent Cox models evaluate D1(t) as a time-varying exposure predicting incident D2 (Surv(tstart, tstop, D2)) among all T2DM patients free of D1 and D2 prior to T2DM diagnosis, WITHOUT excluding reverse-order patients (D2 < D1 patients contribute unexposed person-time and events at D1(t) = 0; same-day diagnoses are treated as unexposed), adjusted for sex, age at T2DM diagnosis, ethnicity, smoking status, alcohol intake, and TDI.",
    "500-iteration patient-level nonparametric bootstrap resamples eligible T2DM patients with replacement to quantify directional consistency (% Prop(D1 < D2) > 0.50), two-sided binomial significance replication (% P < 0.05), and unadjusted person-time incidence rate ratio significance replication (% IRR > 1 & P < 0.05)."
  ),
  stringsAsFactors = FALSE
)

wb <- createWorkbook()
addWorksheet(wb, "Supp_Table_S9_Publication")
writeData(wb, "Supp_Table_S9_Publication", df_s9_pub)
addWorksheet(wb, "Supp_Table_S9_Full_Numeric")
writeData(wb, "Supp_Table_S9_Full_Numeric", df_s9)
addWorksheet(wb, "Footnotes")
writeData(wb, "Footnotes", fn_s9)
saveWorkbook(wb, file.path(OUT_DIR, "tables", "Supp_Table_S9_26pairs_validation.xlsx"), overwrite = TRUE)

cat(">>> TASK 1.5 PASS: Supp Table S9 (26-Pair Validation) exported cleanly! <<<\n")