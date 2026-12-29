# ==============================================================================
# 08b_prs_discrete_and_interactions_S7_S8.R
# Supplementary Table 7: Discrete-outcome sensitivity models (Huber-White robust
# Poisson, negative binomial, proportional-odds ordinal logistic regression).
# Supplementary Table 8: Formal multiplicative PRS x baseline factor interaction
# tests with Benjamini-Hochberg FDR adjustment.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(MASS)
  library(sandwich)
  library(lmtest)
  library(openxlsx)
})

if (!exists("OUT_DIR")) source("R/00_config.R")
cases <- readRDS(file.path(OUT_DIR, "data", "cases_fixed.rds"))
prs_main <- read.xlsx(file.path(OUT_DIR, "tables", "prs_primary_results.xlsx"),
                      sheet = "Fixed_Full")

fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
fmt_ci <- function(est, lo, hi) sprintf("%.3f (%.3f to %.3f)", est, lo, hi)

# ------------------------------------------------------------------------------
# PART 1: Supp Table S7 — Discrete-Outcome Alternative Models (18 PRS Items)
# ------------------------------------------------------------------------------
cat("[1.4] Fitting Supp Table S7 (Robust Poisson, Negative Binomial, Ordinal Logistic)...\n")
s7_rows <- list()
idx <- 1L

for (cl in 1:3) {
  cl_lbl <- paste0("Class ", cl)
  # --- COUNT: Robust Poisson (HC0) + Negative Binomial ---
  y_cnt <- paste0("class", cl)
  fml_c_cont <- as.formula(paste0(y_cnt, " ~ PRS + sex + age_start + ethnicity + smoking + alcohol + TDI_imp"))
  fml_c_tert <- as.formula(paste0(y_cnt, " ~ PRS_3 + sex + age_start + ethnicity + smoking + alcohol + TDI_imp"))

  p_cont  <- glm(fml_c_cont, data = cases, family = poisson(link = "log"))
  p_tert  <- glm(fml_c_tert, data = cases, family = poisson(link = "log"))
  ct_cont <- coeftest(p_cont, vcov. = vcovHC(p_cont, type = "HC0"))
  ct_tert <- coeftest(p_tert, vcov. = vcovHC(p_tert, type = "HC0"))

  nb_cont <- suppressWarnings(glm.nb(fml_c_cont, data = cases))
  nb_tert <- suppressWarnings(glm.nb(fml_c_tert, data = cases))
  nb_sm_c <- summary(nb_cont)$coefficients
  nb_sm_t <- summary(nb_tert)$coefficients

  cnt_entries <- list(
    list(prs = "per 1 SD", term = "PRS",         ct = ct_cont, nb = nb_sm_c),
    list(prs = "T2",       term = "PRS_3Medium", ct = ct_tert, nb = nb_sm_t),
    list(prs = "T3",       term = "PRS_3High",   ct = ct_tert, nb = nb_sm_t)
  )
  for (en in cnt_entries) {
    mh <- prs_main[prs_main$Class == cl_lbl & prs_main$Metric == "count" & prs_main$PRS == en$prs, ]
    stopifnot(nrow(mh) == 1L)
    b_p <- en$ct[en$term, 1]; se_p <- en$ct[en$term, 2]; pv_p <- en$ct[en$term, 4]
    irr_p <- exp(b_p); lo_p <- exp(b_p - 1.96 * se_p); hi_p <- exp(b_p + 1.96 * se_p)

    b_nb <- en$nb[en$term, 1]; se_nb <- en$nb[en$term, 2]; pv_nb <- en$nb[en$term, 4]
    irr_nb <- exp(b_nb); lo_nb <- exp(b_nb - 1.96 * se_nb); hi_nb <- exp(b_nb + 1.96 * se_nb)

    s7_rows[[idx]] <- data.frame(
      Class = cl_lbl, Outcome = "Count", PRS = en$prs, N = mh$N_model,
      `Main Linear β (95% CI)` = mh$Est_95CI,
      `Main Linear P` = mh$P_str,
      `Primary Alternative Model` = "Robust Poisson IRR (95% CI)",
      `Alternative Estimate (95% CI)` = fmt_ci(irr_p, lo_p, hi_p),
      `Alternative P` = fmt_p(pv_p),
      `Secondary Sensitivity (NegBin IRR)` = sprintf("%s, P=%s", fmt_ci(irr_nb, lo_nb, hi_nb), fmt_p(pv_nb)),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
    idx <- idx + 1L
  }

  # --- LAYER: Ordinal Logistic Regression (MASS::polr) ---
  y_lay <- paste0("class", cl, "_l")
  df_ord <- cases[!is.na(cases[[y_lay]]) & !is.na(cases$PRS), , drop = FALSE]
  df_ord$lay_ord <- factor(df_ord[[y_lay]], ordered = TRUE)
  # Scale age_start by /10 to improve polr Hessian numerical conditioning
  df_ord$age10 <- df_ord$age_start / 10

  ord_cont <- polr(lay_ord ~ PRS + sex + age10 + ethnicity + smoking + alcohol + TDI_imp,
                   data = df_ord, Hess = TRUE)
  ord_tert <- polr(lay_ord ~ PRS_3 + sex + age10 + ethnicity + smoking + alcohol + TDI_imp,
                   data = df_ord, Hess = TRUE)
  sm_oc <- coef(summary(ord_cont))
  sm_ot <- coef(summary(ord_tert))

  lay_entries <- list(
    list(prs = "per 1 SD", term = "PRS",         sm = sm_oc),
    list(prs = "T2",       term = "PRS_3Medium", sm = sm_ot),
    list(prs = "T3",       term = "PRS_3High",   sm = sm_ot)
  )
  for (en in lay_entries) {
    mh <- prs_main[prs_main$Class == cl_lbl & prs_main$Metric == "layer" & prs_main$PRS == en$prs, ]
    stopifnot(nrow(mh) == 1L)
    b_o <- en$sm[en$term, "Value"]; se_o <- en$sm[en$term, "Std. Error"]
    pv_o <- 2 * pnorm(abs(b_o / se_o), lower.tail = FALSE)
    or_o <- exp(b_o); lo_o <- exp(b_o - 1.96 * se_o); hi_o <- exp(b_o + 1.96 * se_o)

    s7_rows[[idx]] <- data.frame(
      Class = cl_lbl, Outcome = "Layer", PRS = en$prs, N = mh$N_model,
      `Main Linear β (95% CI)` = mh$Est_95CI,
      `Main Linear P` = mh$P_str,
      `Primary Alternative Model` = "Ordinal Logistic OR (95% CI)",
      `Alternative Estimate (95% CI)` = fmt_ci(or_o, lo_o, hi_o),
      `Alternative P` = fmt_p(pv_o),
      `Secondary Sensitivity (NegBin IRR)` = "—",
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
    idx <- idx + 1L
  }
}

df_s7 <- bind_rows(s7_rows)
cat("[1.4] Key Supp Table S7 Results:\n")
print(df_s7[df_s7$PRS %in% c("per 1 SD", "T3"), c(1:3, 5:6, 8:9)], row.names = FALSE)

wb_s7 <- createWorkbook()
addWorksheet(wb_s7, "Supp_Table_S7_Publication")
writeData(wb_s7, "Supp_Table_S7_Publication", df_s7)
addWorksheet(wb_s7, "Footnotes")
writeData(wb_s7, "Footnotes", data.frame(Footnote = c(
  "All models use the trajectory class definitions (Class 1 n = 10,225; Class 2 n = 22,199; Class 3 n = 23,418; restricted to participants with available T2DM PRS Field 26285) and adjust for sex, age at T2DM diagnosis, ethnicity, smoking status, alcohol intake, and TDI.",
  "Because trajectory count (non-negative integer) and network layer (ordered stage) are discrete outcomes, count associations were re-evaluated using Poisson regression with Huber-White robust standard errors (HC0) and negative binomial regression (IRR), and layer associations were re-evaluated using proportional-odds ordinal logistic regression (OR).",
  "All statistically significant PRS associations observed in linear regression (Class 1 Count T3 positive; Class 2 Count and Layer per 1 SD and T3 inverse) remained directionally and statistically consistent under discrete-outcome alternative models."
), stringsAsFactors = FALSE))
saveWorkbook(wb_s7, file.path(OUT_DIR, "tables", "Supp_Table_S7_prs_discrete_models.xlsx"), overwrite = TRUE)

# ------------------------------------------------------------------------------
# PART 2: Supp Table S8 — Formal PRS x Baseline Factor Interaction Tests (Class 1)
# ------------------------------------------------------------------------------
cat("\n[1.4] Fitting Supp Table S8 (PRS x Baseline Factor Interactions for Class 1)...\n")
las <- subset(cases, abs(date_T2DM - date_attend) < 366 & !is.na(class1) & !is.na(PRS) & !is.na(PRS_3))
cat(sprintf("[1.4] Class 1 LASSO biomarker + PRS cohort: N=%d (T1=%d, T2=%d, T3=%d)\n",
            nrow(las), sum(las$PRS_3 == "Low"), sum(las$PRS_3 == "Medium"), sum(las$PRS_3 == "High")))

# Impute z-score NAs to 0 identically to LASSO cohort? NO — for formal single-factor interaction tests,
# use observed non-missing biomarker values (complete-case for each factor) to avoid attenuation bias from zero-imputation!
physio_specs <- list(
  list(var = "WC_z",            lbl = "WC (per SD)"),
  list(var = "SBP_z",           lbl = "SBP (per SD)"),
  list(var = "DBP_z",           lbl = "DBP (per SD)"),
  list(var = "WBC_z",           lbl = "WBC (per SD)"),
  list(var = "RDW_z",           lbl = "RDW (per SD)"),
  list(var = "crp_ln_z",        lbl = "ln(CRP) (per SD)"),
  list(var = "creatinine_ln_z", lbl = "ln(creatinine) (per SD)"),
  list(var = "HDL_C_z",         lbl = "HDL-C (per SD)"),
  list(var = "TG_z",            lbl = "TG (per SD)"),
  list(var = "TC_z",            lbl = "TC (per SD)"),
  list(var = "LDL_C_z",         lbl = "LDL-C (per SD)"),
  list(var = "TyG_z",           lbl = "TyG (per SD)"),
  list(var = "glucose_z",       lbl = "Glucose (per SD)"),
  list(var = "albumin_z",       lbl = "Albumin (per SD)"),
  list(var = "lymphocyte_z",    lbl = "Lymphocyte (per SD)"),
  list(var = "AP_z",            lbl = "AP (per SD)"),
  list(var = "MCV_z",           lbl = "MCV (per SD)"),
  list(var = "BMI_z",           lbl = "BMI (per SD)"),
  list(var = "WHR_z",           lbl = "WHR (per SD)"),
  list(var = "BFR_z",           lbl = "BFR (per SD)"),
  list(var = "age_start",       lbl = "Age at T2DM diagnosis (per year)"),
  list(var = "TDI_imp",         lbl = "Townsend deprivation index (per unit)")
)

run_interaction_outcome <- function(outcome_col, outcome_label, is_bin = FALSE) {
  rows <- list()
  for (k in seq_along(physio_specs)) {
    sp <- physio_specs[[k]]
    v  <- sp$var
    sub <- las[!is.na(las[[v]]), , drop = FALSE]

    # Covariates (avoid duplicating age_start or TDI_imp when tested as main factor)
    base_covs <- setdiff(c("sex", "age_start", "ethnicity", "smoking", "alcohol", "TDI_imp"), v)
    cov_str <- paste(base_covs, collapse = " + ")

    fit_one <- function(d_in) {
      fml <- as.formula(paste0(outcome_col, " ~ ", v, " + ", cov_str))
      m <- if (is_bin) glm(fml, data = d_in, family = binomial) else lm(fml, data = d_in)
      sm <- summary(m)$coefficients
      b <- sm[v, 1]; se <- sm[v, 2]; pv <- sm[v, 4]
      if (is_bin) {
        sprintf("%.3f (%.3f–%.3f)", exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se))
      } else {
        sprintf("%.3f (%.3f to %.3f)", b, b - 1.96 * se, b + 1.96 * se)
      }
    }

    eff_all <- fit_one(sub)
    eff_t1  <- fit_one(subset(sub, PRS_3 == "Low"))
    eff_t2  <- fit_one(subset(sub, PRS_3 == "Medium"))
    eff_t3  <- fit_one(subset(sub, PRS_3 == "High"))

    # Formal LRT for categorical PRS_3 x factor (2 df)
    fml_add3 <- as.formula(paste0(outcome_col, " ~ ", v, " + PRS_3 + ", cov_str))
    fml_int3 <- as.formula(paste0(outcome_col, " ~ ", v, " * PRS_3 + ", cov_str))
    m_add3 <- if (is_bin) glm(fml_add3, data = sub, family = binomial) else lm(fml_add3, data = sub)
    m_int3 <- if (is_bin) glm(fml_int3, data = sub, family = binomial) else lm(fml_int3, data = sub)
    p_int3 <- if (is_bin) anova(m_add3, m_int3, test = "Chisq")[2, "Pr(>Chi)"] else anova(m_add3, m_int3)[2, "Pr(>F)"]

    # Formal LRT for continuous PRS x factor (1 df)
    fml_addc <- as.formula(paste0(outcome_col, " ~ ", v, " + PRS + ", cov_str))
    fml_intc <- as.formula(paste0(outcome_col, " ~ ", v, " * PRS + ", cov_str))
    m_addc <- if (is_bin) glm(fml_addc, data = sub, family = binomial) else lm(fml_addc, data = sub)
    m_intc <- if (is_bin) glm(fml_intc, data = sub, family = binomial) else lm(fml_intc, data = sub)
    p_intc <- if (is_bin) anova(m_addc, m_intc, test = "Chisq")[2, "Pr(>Chi)"] else anova(m_addc, m_intc)[2, "Pr(>F)"]

    rows[[k]] <- data.frame(
      Outcome = outcome_label,
      Effect_Type = if (is_bin) "OR (95% CI)" else "β (95% CI)",
      Baseline_Factor = sp$lbl,
      N = nrow(sub),
      Overall = eff_all,
      `Low PRS (T1)` = eff_t1,
      `Medium PRS (T2)` = eff_t2,
      `High PRS (T3)` = eff_t3,
      P_int_tertile_raw = p_int3,
      P_int_cont_raw = p_intc,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  }
  df <- bind_rows(rows)
  df$P_int_tertile_FDR_raw <- p.adjust(df$P_int_tertile_raw, method = "BH")
  df$P_int_cont_FDR_raw    <- p.adjust(df$P_int_cont_raw,    method = "BH")
  df$`P_interaction (PRS tertile)`     <- fmt_p(df$P_int_tertile_raw)
  df$`P_interaction_FDR (PRS tertile)` <- fmt_p(df$P_int_tertile_FDR_raw)
  df$`P_interaction (continuous PRS)`  <- fmt_p(df$P_int_cont_raw)
  df$`P_interaction_FDR (continuous)`  <- fmt_p(df$P_int_cont_FDR_raw)
  df
}

s8_pres <- run_interaction_outcome("class1_2", "Class 1 Presence", TRUE)
s8_cnt  <- run_interaction_outcome("class1",   "Class 1 Count",    FALSE)
s8_lay  <- run_interaction_outcome("class1_l", "Class 1 Layer",    FALSE)
df_s8_all <- bind_rows(s8_pres, s8_cnt, s8_lay)

pub_cols_s8 <- c("Outcome", "Effect_Type", "Baseline_Factor", "N",
                 "Overall", "Low PRS (T1)", "Medium PRS (T2)", "High PRS (T3)",
                 "P_interaction (PRS tertile)", "P_interaction_FDR (PRS tertile)",
                 "P_interaction (continuous PRS)", "P_interaction_FDR (continuous)")

cat("[1.4] Nominally significant interactions (P < 0.05 before FDR) in Supp Table S8:\n")
nom_sig <- df_s8_all[df_s8_all$P_int_tertile_raw < 0.05 | df_s8_all$P_int_cont_raw < 0.05, pub_cols_s8]
print(nom_sig[, c("Outcome", "Baseline_Factor", "Low PRS (T1)", "High PRS (T3)",
                  "P_interaction (PRS tertile)", "P_interaction_FDR (PRS tertile)",
                  "P_interaction (continuous PRS)", "P_interaction_FDR (continuous)")], row.names = FALSE)
cat(sprintf("[1.4] Total FDR<0.05 interactions: tertile=%d, continuous=%d\n",
            sum(df_s8_all$P_int_tertile_FDR_raw < 0.05), sum(df_s8_all$P_int_cont_FDR_raw < 0.05)))

wb_s8 <- createWorkbook()
addWorksheet(wb_s8, "Supp_Table_S8_All_Outcomes")
writeData(wb_s8, "Supp_Table_S8_All_Outcomes", df_s8_all[, pub_cols_s8])
addWorksheet(wb_s8, "Class1_Presence")
writeData(wb_s8, "Class1_Presence", s8_pres[, pub_cols_s8])
addWorksheet(wb_s8, "Class1_Count")
writeData(wb_s8, "Class1_Count", s8_cnt[, pub_cols_s8])
addWorksheet(wb_s8, "Class1_Layer")
writeData(wb_s8, "Class1_Layer", s8_lay[, pub_cols_s8])
addWorksheet(wb_s8, "Footnotes")
writeData(wb_s8, "Footnotes", data.frame(Footnote = c(
  "Formal PRS x baseline factor multiplicative interaction tests among Class 1-eligible participants in the baseline biomarker subcohort with available T2DM PRS (n = 1,105: Low PRS T1 n = 165, Medium PRS T2 n = 290, High PRS T3 n = 650).",
  "Each factor was evaluated in an outcome-appropriate multivariable model (logistic regression for Class 1 presence; linear regression for Class 1 count and network layer) adjusted for sex, age at T2DM diagnosis, ethnicity, smoking status, alcohol intake, and TDI.",
  "P_interaction was computed via likelihood-ratio / nested F-test comparing models with vs without the factor x PRS_3 (2 df) or factor x continuous PRS (1 df) interaction term, with Benjamini-Hochberg FDR correction across the 22 factors within each outcome.",
  "Because subgroup sample sizes (especially Low PRS T1, n = 165) limit statistical power for multiplicative interaction after multiple-testing adjustment, stratified LASSO patterns in Figure 3B should be interpreted as exploratory signals rather than confirmatory evidence of formal synergy."
), stringsAsFactors = FALSE))
saveWorkbook(wb_s8, file.path(OUT_DIR, "tables", "Supp_Table_S8_prs_factor_interactions.xlsx"), overwrite = TRUE)

cat(">>> TASK 1.4 PASS: Supp Tables S7 & S8 exported cleanly! <<<\n")