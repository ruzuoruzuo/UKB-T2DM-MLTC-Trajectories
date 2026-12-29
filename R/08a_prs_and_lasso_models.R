# ==============================================================================
# 08a_prs_and_lasso_models.R
# T2DM Standard PRS (UKB Field 26285) associations with trajectory class
# presence, count, and highest network layer (Figure 3A) and baseline LASSO
# screening setup.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(openxlsx)
  library(forestploter)
  library(glmnet)
  library(pheatmap)
  library(grid)
  library(gridExtra)
})

if (!exists("OUT_DIR")) source("R/00_config.R")
cases_base <- readRDS(file.path(OUT_DIR, "data", "cases_baseline.rds"))
cases_fix  <- readRDS(file.path(OUT_DIR, "data", "cases_fixed.rds"))

# ==============================================================================
# PART A: PRS Regression (27 Models) & Figure 3A
# ==============================================================================
fit_prs_models <- function(df) {
  out <- list()
  idx <- 1L
  for (cl_idx in 1:3) {
    cl_lbl <- paste0("Class ", cl_idx)
    specs <- list(
      list(metric = "presence", outcome = paste0("class", cl_idx, "_2"), is_bin = TRUE),
      list(metric = "count",    outcome = paste0("class", cl_idx),      is_bin = FALSE),
      list(metric = "layer",    outcome = paste0("class", cl_idx, "_l"),is_bin = FALSE)
    )
    for (sp in specs) {
      # 1) Continuous PRS (per 1 SD)
      fml_c <- as.formula(paste0(sp$outcome, " ~ PRS + sex + age_start + ethnicity + smoking + alcohol + TDI_imp"))
      fit_c <- if (sp$is_bin) glm(fml_c, data = df, family = binomial) else lm(fml_c, data = df)
      sm_c  <- summary(fit_c)$coefficients
      ci_c  <- suppressMessages(confint(fit_c, parm = "PRS"))
      est_c <- coef(fit_c)[["PRS"]]
      lo_c  <- ci_c[1]; hi_c <- ci_c[2]; pv_c <- sm_c["PRS", 4]

      # 2) Tertiles PRS_3 (Medium = T2, High = T3 vs Low = T1)
      fml_t <- as.formula(paste0(sp$outcome, " ~ PRS_3 + sex + age_start + ethnicity + smoking + alcohol + TDI_imp"))
      fit_t <- if (sp$is_bin) glm(fml_t, data = df, family = binomial) else lm(fml_t, data = df)
      sm_t  <- summary(fit_t)$coefficients
      ci_t  <- suppressMessages(confint(fit_t, parm = c("PRS_3Medium", "PRS_3High")))

      entries <- list(
        list(prs_lbl = "per 1 SD", term = "PRS",         est = est_c, lo = lo_c, hi = hi_c, pv = pv_c, n = nobs(fit_c)),
        list(prs_lbl = "T2",       term = "PRS_3Medium", est = coef(fit_t)[["PRS_3Medium"]], lo = ci_t["PRS_3Medium", 1], hi = ci_t["PRS_3Medium", 2], pv = sm_t["PRS_3Medium", 4], n = nobs(fit_t)),
        list(prs_lbl = "T3",       term = "PRS_3High",   est = coef(fit_t)[["PRS_3High"]],   lo = ci_t["PRS_3High", 1],   hi = ci_t["PRS_3High", 2],   pv = sm_t["PRS_3High", 4],   n = nobs(fit_t))
      )
      for (en in entries) {
        if (sp$is_bin) {
          val <- exp(en$est); lwr <- exp(en$lo); upr <- exp(en$hi)
          str_ci <- sprintf("%.3f (%.3f to %.3f)", val, lwr, upr)
          eff_type <- "OR"
        } else {
          val <- en$est; lwr <- en$lo; upr <- en$hi
          str_ci <- sprintf("%.3f (%.3f to %.3f)", val, lwr, upr)
          eff_type <- "beta"
        }
        out[[idx]] <- data.frame(
          Class = cl_lbl,
          Metric = sp$metric,
          Effect_Type = eff_type,
          PRS = en$prs_lbl,
          Term = en$term,
          N_model = en$n,
          Est = val,
          Lower = lwr,
          Upper = upr,
          Est_95CI = str_ci,
          P_raw = en$pv,
          P_str = ifelse(en$pv < 0.001, "<0.001", sprintf("%.3f", en$pv)),
          stringsAsFactors = FALSE
        )
        idx <- idx + 1L
      }
    }
  }
  bind_rows(out)
}

cat("[Step 5A] Fitting Baseline & Fixed PRS regression models (27 models each)...\n")
prs_base <- fit_prs_models(cases_base)
prs_fix  <- fit_prs_models(cases_fix)

prs_comp <- full_join(
  prs_base %>% select(Class, Metric, Effect_Type, PRS, N_base = N_model, Est_base = Est, Lower_base = Lower, Upper_base = Upper, Est_95CI_base = Est_95CI, P_base = P_str),
  prs_fix  %>% select(Class, Metric, Effect_Type, PRS, N_fix  = N_model, Est_fix  = Est, Lower_fix  = Lower, Upper_fix  = Upper, Est_95CI_fix  = Est_95CI, P_fix  = P_str),
  by = c("Class", "Metric", "Effect_Type", "PRS")
) %>%
  mutate(Est_diff = Est_fix - Est_base)

# Hard Negative-Control & Target-Value Assertions
get_prs <- function(df, cl, mt, pr) df$Est[df$Class == cl & df$Metric == mt & df$PRS == pr]
get_p   <- function(df, cl, mt, pr) df$P_raw[df$Class == cl & df$Metric == mt & df$PRS == pr]

nc_prs_c2_pres <- max(abs(prs_fix$Est[prs_fix$Class == "Class 2" & prs_fix$Metric == "presence"] -
                          prs_base$Est[prs_base$Class == "Class 2" & prs_base$Metric == "presence"]))
nc_prs_c2_cnt  <- max(abs(prs_fix$Est[prs_fix$Class == "Class 2" & prs_fix$Metric == "count"] -
                          prs_base$Est[prs_base$Class == "Class 2" & prs_base$Metric == "count"]))
nc_prs_c3_all  <- max(abs(prs_fix$Est[prs_fix$Class == "Class 3"] -
                          prs_base$Est[prs_base$Class == "Class 3"]))
stopifnot(nc_prs_c2_pres < 1e-10, nc_prs_c2_cnt < 1e-10, nc_prs_c3_all < 1e-10)

stopifnot(round(get_prs(prs_fix, "Class 1", "count", "T3"), 3) == 0.103)
stopifnot(round(get_p(prs_fix,   "Class 1", "count", "T3"), 3) == 0.025)
stopifnot(round(get_prs(prs_fix, "Class 2", "presence", "per 1 SD"), 3) == 0.959)
stopifnot(round(get_prs(prs_fix, "Class 2", "count", "per 1 SD"), 3) == -0.009)
stopifnot(round(get_prs(prs_fix, "Class 2", "count", "T3"), 3) == -0.026)
stopifnot(round(get_prs(prs_fix, "Class 2", "layer", "per 1 SD"), 3) == -0.012)
stopifnot(round(get_prs(prs_fix, "Class 2", "layer", "T3"), 3) == -0.042)
stopifnot(get_p(prs_fix, "Class 2", "layer", "per 1 SD") < 0.05)
stopifnot(get_p(prs_fix, "Class 2", "layer", "T3") < 0.05)

cat(sprintf("[Step 5A] PRS NEGATIVE CONTROLS PASS (C2_pres=%.2e, C2_cnt=%.2e, C3_all=%.2e)\n",
            nc_prs_c2_pres, nc_prs_c2_cnt, nc_prs_c3_all))
print(prs_comp %>% filter(
  (Class == "Class 1" & Metric == "count" & PRS == "T3") |
  (Class == "Class 2" & PRS %in% c("per 1 SD", "T3"))
) %>% select(Class, Metric, PRS, Est_95CI_base, P_base, Est_95CI_fix, P_fix))

wb_prs <- createWorkbook()
addWorksheet(wb_prs, "Comparison_Base_vs_Fixed")
writeData(wb_prs, "Comparison_Base_vs_Fixed", prs_comp)
addWorksheet(wb_prs, "Fixed_Full")
writeData(wb_prs, "Fixed_Full", prs_fix)
addWorksheet(wb_prs, "Baseline_Full")
writeData(wb_prs, "Baseline_Full", prs_base)
saveWorkbook(wb_prs, file.path(OUT_DIR, "tables", "prs_primary_results.xlsx"), overwrite = TRUE)

# Build Figure 3A (forestploter, matching fin2 p.24)
prs_rows <- data.frame(
  Class_disp = c("1", "", "", "", "2", "", "", "", "3", "", "", ""),
  Class_key  = rep(c("Class 1", "Class 2", "Class 3"), each = 4),
  PRS        = rep(c("per 1 SD", "T1 (ref.)", "T2", "T3"), times = 3),
  stringsAsFactors = FALSE
)
extract_prs_col <- function(df_res, metric, ref_val) {
  est <- lo <- hi <- numeric(nrow(prs_rows))
  for (i in seq_len(nrow(prs_rows))) {
    if (prs_rows$PRS[i] == "T1 (ref.)") {
      est[i] <- ref_val; lo[i] <- ref_val; hi[i] <- ref_val
    } else {
      h <- df_res[df_res$Class == prs_rows$Class_key[i] & df_res$Metric == metric & df_res$PRS == prs_rows$PRS[i], ]
      stopifnot(nrow(h) == 1L)
      est[i] <- h$Est; lo[i] <- h$Lower; hi[i] <- h$Upper
    }
  }
  list(est = est, lo = lo, hi = hi)
}
p3a_pres <- extract_prs_col(prs_fix, "presence", 1)
p3a_cnt  <- extract_prs_col(prs_fix, "count",    0)
p3a_lay  <- extract_prs_col(prs_fix, "layer",    0)

df_3a_tbl <- data.frame(
  Class = prs_rows$Class_disp,
  PRS   = prs_rows$PRS,
  `OR for presence` = paste(rep(" ", 26), collapse = " "),
  `β for count`     = paste(rep(" ", 26), collapse = " "),
  `β for layer`     = paste(rep(" ", 26), collapse = " "),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

tm_3a <- forest_theme(
  base_size = 11,
  ci_pch = 1,
  ci_lwd = 1.2,
  refline_gp = gpar(lwd = 1, lty = "dashed", col = "grey30")
)
p_fig3a <- forest(
  df_3a_tbl,
  est   = list(p3a_pres$est, p3a_cnt$est, p3a_lay$est),
  lower = list(p3a_pres$lo,  p3a_cnt$lo,  p3a_lay$lo),
  upper = list(p3a_pres$hi,  p3a_cnt$hi,  p3a_lay$hi),
  ci_column = c(3, 4, 5),
  ref_line = c(1, 0, 0),
  xlim = list(c(0.72, 1.32), c(-0.08, 0.22), c(-0.13, 0.19)),
  ticks_at = list(c(0.8, 0.9, 1, 1.1, 1.2),
                  c(-0.05, 0, 0.05, 0.10, 0.15),
                  c(-0.10, -0.05, 0, 0.05, 0.10, 0.15)),
  sizes = 0.35,
  theme = tm_3a
)

png(file.path(OUT_DIR, "plots", "Figure_3A_prs_forest.png"), width = 2750, height = 1350, res = 300)
grid.newpage(); plot(p_fig3a)
dev.off()
pdf(file.path(OUT_DIR, "plots", "Figure_3A_prs_forest.pdf"), width = 9.2, height = 4.5)
grid.newpage(); plot(p_fig3a)
dev.off()

# ==============================================================================
# PART B: LASSO Regression (2a Primary + 2b Sensitivity)
# ==============================================================================
pred_cols <- c(
  "sex_n", "age_start", "ethnicity_n",
  "smoking_n", "alcohol_n", "sleep_hour_n", "TDI_imp",
  "BMI_z", "WC_z", "WHR_z", "BFR_z", "SBP_z",
  "DBP_z", "TG_z", "TC_z", "HDL_C_z", "LDL_C_z", "TyG_z",
  "glucose_z", "albumin_z", "creatinine_ln_z", "crp_ln_z", "lymphocyte_z",
  "AP_z", "MCV_z", "RDW_z", "WBC_z"
)

factor_labels_plot <- c(
  "Sex", "Age at baseline", "Ethnicity",
  "Smoking", "Alcohol", "Sleep hours", "TDI",
  "BMI", "WC", "WHR", "BFR", "SBP",
  "DBP", "TG", "TC", "HDL-C", "LDL-C", "TyG",
  "Glucose", "Albumin", "ln(creatinine)", "ln(CRP)", "Lymphocyte",
  "AP", "MCV", "RDW", "WBC"
)

factor_labels_table <- c(
  "sex, female", "age at baseline, years", "ethnicity",
  "smoking status", "alcohol intake", "sleep hours", "TDI",
  "BMI (kg/m2)", "WC (cm)", "WHR", "BFR", "SBP (mmHg)",
  "DBP (mmHg)", "TG (mmol/L)", "TC (mmol/L)", "HDL-C (mmol/L)", "LDL-C (mmol/L)", "TyG",
  "glucose (mmol/L)", "albumin (g/dL)", "ln creatinine (μmol/L)", "ln CRP (mg/L)", "lymphocyte (%)",
  "AP (U/L)", "MCV (fL)", "RDW (%)", "WBC (1000/μL)"
)

prep_lasso_df <- function(df) {
  d <- subset(df, abs(date_T2DM - date_attend) < 366)
  z_cols <- pred_cols[grepl("_z$", pred_cols)]
  for (zc in z_cols) {
    d[[zc]][is.na(d[[zc]])] <- 0
  }
  d$sex_n <- ifelse(d$sex == "Male", 0, ifelse(d$sex == "Female", 1, NA_real_))
  d$ethnicity_n <- factor(ifelse(d$ethnicity == "British", 0,
                          ifelse(d$ethnicity == "Other white", 1, 2)), levels = c(0, 1, 2))
  d$smoking_n <- factor(ifelse(d$smoking == "never", 0,
                        ifelse(d$smoking == "previous", 1,
                        ifelse(d$smoking == "current", 2, 3))), levels = c(0, 1, 2, 3))
  d$alcohol_n <- factor(ifelse(is.na(d$alcohol) | d$alcohol == "missing", 3,
                        ifelse(d$alcohol == "never", 0,
                        ifelse(d$alcohol == "moderate", 1, 2))), levels = c(0, 1, 2, 3))
  d$sleep_hour_n <- factor(ifelse(d$sleep_hour == "1", 0,
                           ifelse(d$sleep_hour == "2", 1,
                           ifelse(d$sleep_hour == "3", 2, 3))), levels = c(0, 1, 2, 3))
  d
}

fit_lasso_2a <- function(sub_df, outcome_col) {
  # Exact reproduction of p2c12_factors.R: as.matrix(predictors) -> character -> numeric in glmnet
  X_chr <- as.matrix(sub_df[, pred_cols, drop = FALSE])
  X_num <- apply(X_chr, 2, as.numeric)
  colnames(X_num) <- pred_cols
  Y <- sub_df[[outcome_col]]
  set.seed(1)
  fit_path <- glmnet(X_num, Y, alpha = 1)
  cv_fit   <- cv.glmnet(X_num, Y, alpha = 1)
  cf <- as.numeric(coef(cv_fit, s = "lambda.min"))[-1]
  names(cf) <- pred_cols
  list(coef = cf, fit_path = fit_path, cv_fit = cv_fit, n = nrow(sub_df), lambda_min = cv_fit$lambda.min)
}

cat("[Step 5B] Verifying LASSO baseline reproduction against fin2 p.24 & Supp Table 4...\n")
las_base <- prep_lasso_df(cases_base)
las_fix  <- prep_lasso_df(cases_fix)

stopifnot(nrow(las_base) == 3428L, nrow(las_fix) == 3428L)
stopifnot(sum(!is.na(las_base$class1)) == 1160L, sum(!is.na(las_fix$class1)) == 1151L)

# Check exact baseline reproduction on Class 1 Total
b_c1_sub <- subset(las_base, !is.na(class1))
b_c1_p <- fit_lasso_2a(b_c1_sub, "class1_2")
b_c1_c <- fit_lasso_2a(b_c1_sub, "class1")
b_c1_l <- fit_lasso_2a(b_c1_sub, "class1_l")
cat(sprintf("Baseline LASSO C1 check (vs fin2 p.24): WC=(%.3f, %.3f, %.3f) [expect 0.057, 0.109, 0.133]; SBP=(%.3f, %.3f, %.3f) [expect 0.075, 0.108, 0.106]\n",
            b_c1_p$coef["WC_z"], b_c1_c$coef["WC_z"], b_c1_l$coef["WC_z"],
            b_c1_p$coef["SBP_z"], b_c1_c$coef["SBP_z"], b_c1_l$coef["SBP_z"]))

# Run unified 2a LASSO on cases_fix across ALL 3 classes (Supp Table 4)
run_supp_table4_2a <- function(las_df) {
  out_cols <- list()
  models_c1 <- list()
  n_map <- c()
  for (cl in 1:3) {
    sub <- las_df[!is.na(las_df[[paste0("class", cl)]]), , drop = FALSE]
    n_map[paste0("Class", cl)] <- nrow(sub)
    m_p <- fit_lasso_2a(sub, paste0("class", cl, "_2"))
    m_c <- fit_lasso_2a(sub, paste0("class", cl))
    m_l <- fit_lasso_2a(sub, paste0("class", cl, "_l"))
    out_cols[[paste0("C", cl, "_presence")]] <- m_p$coef
    out_cols[[paste0("C", cl, "_count")]]    <- m_c$coef
    out_cols[[paste0("C", cl, "_layer")]]    <- m_l$coef
    if (cl == 1) {
      models_c1 <- list(presence = m_p, count = m_c, layer = m_l)
    }
  }
  df_out <- data.frame(Factor = factor_labels_table, Plot_Label = factor_labels_plot,
                       lapply(out_cols, round, 3), stringsAsFactors = FALSE)
  df_raw <- data.frame(Factor = factor_labels_table, Plot_Label = factor_labels_plot,
                       out_cols, stringsAsFactors = FALSE)
  list(rounded = df_out, raw = df_raw, models_c1 = models_c1, n_map = n_map)
}

st4_base <- run_supp_table4_2a(las_base)
st4_fix  <- run_supp_table4_2a(las_fix)

# Negative-control check on Class 3 LASSO (0 patients changed!)
max_diff_c3_lasso <- max(abs(
  as.matrix(st4_fix$raw[, c("C3_presence", "C3_count", "C3_layer")]) -
  as.matrix(st4_base$raw[, c("C3_presence", "C3_count", "C3_layer")])
))
stopifnot(max_diff_c3_lasso < 1e-12)
cat(sprintf("[Step 5B] Supp Table 4 LASSO Class 3 negative control PASS (max diff=%.2e); Fixed Ns: C1=%d, C2=%d, C3=%d\n",
            max_diff_c3_lasso, st4_fix$n_map["Class1"], st4_fix$n_map["Class2"], st4_fix$n_map["Class3"]))

# Run unified 2a LASSO on Class 1 across Total + PRS T1 / T2 / T3 (Figure 3B)
run_fig3b_strata_2a <- function(las_df) {
  c1_all <- subset(las_df, !is.na(class1))
  strata <- list(
    list(key = "Total", df = c1_all),
    list(key = "PRS_T1", df = subset(c1_all, !is.na(PRS_3) & PRS_3 == "Low")),
    list(key = "PRS_T2", df = subset(c1_all, !is.na(PRS_3) & PRS_3 == "Medium")),
    list(key = "PRS_T3", df = subset(c1_all, !is.na(PRS_3) & PRS_3 == "High"))
  )
  cols <- list()
  ns <- c()
  for (st in strata) {
    ns[st$key] <- nrow(st$df)
    cols[[paste0(st$key, "_presence")]] <- fit_lasso_2a(st$df, "class1_2")$coef
    cols[[paste0(st$key, "_count")]]    <- fit_lasso_2a(st$df, "class1")$coef
    cols[[paste0(st$key, "_layer")]]    <- fit_lasso_2a(st$df, "class1_l")$coef
  }
  mat_raw <- do.call(cbind, cols)
  rownames(mat_raw) <- factor_labels_plot
  list(mat = mat_raw, n_strata = ns)
}

f3b_base <- run_fig3b_strata_2a(las_base)
f3b_fix  <- run_fig3b_strata_2a(las_fix)
cat(sprintf("[Step 5B] Class 1 PRS strata Ns (Fixed): Total=%d, T1=%d, T2=%d, T3=%d\n",
            f3b_fix$n_strata["Total"], f3b_fix$n_strata["PRS_T1"],
            f3b_fix$n_strata["PRS_T2"], f3b_fix$n_strata["PRS_T3"]))

# Save Supp Table 4 & Figure 3B source workbooks
wb_st4 <- createWorkbook()
addWorksheet(wb_st4, "SuppTable4_Fixed_2a")
writeData(wb_st4, "SuppTable4_Fixed_2a", st4_fix$rounded)
addWorksheet(wb_st4, "SuppTable4_Baseline_2a")
writeData(wb_st4, "SuppTable4_Baseline_2a", st4_base$rounded)
addWorksheet(wb_st4, "Diff_Fixed_minus_Base")
diff_st4 <- st4_fix$rounded
for (cn in names(diff_st4)[3:11]) diff_st4[[cn]] <- round(st4_fix$raw[[cn]] - st4_base$raw[[cn]], 3)
writeData(wb_st4, "Diff_Fixed_minus_Base", diff_st4)
saveWorkbook(wb_st4, file.path(OUT_DIR, "tables", "Supp_Table_4_lasso_all_classes.xlsx"), overwrite = TRUE)

wb_f3b <- createWorkbook()
addWorksheet(wb_f3b, "Fig3B_Fixed_2a")
writeData(wb_f3b, "Fig3B_Fixed_2a", data.frame(Factor = rownames(f3b_fix$mat), round(f3b_fix$mat, 3), check.names = FALSE))
addWorksheet(wb_f3b, "Fig3B_Baseline_2a")
writeData(wb_f3b, "Fig3B_Baseline_2a", data.frame(Factor = rownames(f3b_base$mat), round(f3b_base$mat, 3), check.names = FALSE))
addWorksheet(wb_f3b, "Strata_Sample_Sizes")
writeData(wb_f3b, "Strata_Sample_Sizes", data.frame(
  Stratum = names(f3b_fix$n_strata),
  N_Baseline = as.integer(f3b_base$n_strata),
  N_Fixed = as.integer(f3b_fix$n_strata)
))
saveWorkbook(wb_f3b, file.path(OUT_DIR, "tables", "Figure_3B_lasso_class1_prs_strata.xlsx"), overwrite = TRUE)

# ------------------------------------------------------------------------------
# Also compute Option 2b Sensitivity (model.matrix dummies + family="binomial" for presence)
# ------------------------------------------------------------------------------
cat("[Step 5B] Running Option 2b sensitivity (model.matrix dummies + binomial presence)...\n")
fit_lasso_2b <- function(sub_df, outcome_col, is_bin = FALSE) {
  fml_x <- as.formula(paste0("~ ", paste(pred_cols, collapse = " + ")))
  X <- model.matrix(fml_x, data = sub_df)[, -1, drop = FALSE]
  Y <- sub_df[[outcome_col]]
  set.seed(1)
  cv_fit <- cv.glmnet(X, Y, alpha = 1, family = if (is_bin) "binomial" else "gaussian")
  cf <- as.numeric(coef(cv_fit, s = "lambda.min"))[-1]
  names(cf) <- colnames(X)
  cf
}

c1_fix_las <- subset(las_fix, !is.na(class1))
c2_fix_las <- subset(las_fix, !is.na(class2))
c3_fix_las <- subset(las_fix, !is.na(class3))

sens_2b_all <- data.frame(
  Term = names(fit_lasso_2b(c1_fix_las, "class1_2", TRUE)),
  C1_presence_logit = round(fit_lasso_2b(c1_fix_las, "class1_2", TRUE), 3),
  C1_count          = round(fit_lasso_2b(c1_fix_las, "class1",   FALSE), 3),
  C1_layer          = round(fit_lasso_2b(c1_fix_las, "class1_l", FALSE), 3),
  C2_presence_logit = round(fit_lasso_2b(c2_fix_las, "class2_2", TRUE), 3),
  C2_count          = round(fit_lasso_2b(c2_fix_las, "class2",   FALSE), 3),
  C2_layer          = round(fit_lasso_2b(c2_fix_las, "class2_l", FALSE), 3),
  C3_presence_logit = round(fit_lasso_2b(c3_fix_las, "class3_2", TRUE), 3),
  C3_count          = round(fit_lasso_2b(c3_fix_las, "class3",   FALSE), 3),
  C3_layer          = round(fit_lasso_2b(c3_fix_las, "class3_l", FALSE), 3),
  stringsAsFactors = FALSE
)

c1_t1 <- subset(c1_fix_las, !is.na(PRS_3) & PRS_3 == "Low")
c1_t2 <- subset(c1_fix_las, !is.na(PRS_3) & PRS_3 == "Medium")
c1_t3 <- subset(c1_fix_las, !is.na(PRS_3) & PRS_3 == "High")
sens_2b_c1_prs <- data.frame(
  Term = sens_2b_all$Term,
  Total_pres  = sens_2b_all$C1_presence_logit,
  Total_cnt   = sens_2b_all$C1_count,
  Total_lay   = sens_2b_all$C1_layer,
  PRST1_pres  = round(fit_lasso_2b(c1_t1, "class1_2", TRUE), 3),
  PRST1_cnt   = round(fit_lasso_2b(c1_t1, "class1",   FALSE), 3),
  PRST1_lay   = round(fit_lasso_2b(c1_t1, "class1_l", FALSE), 3),
  PRST2_pres  = round(fit_lasso_2b(c1_t2, "class1_2", TRUE), 3),
  PRST2_cnt   = round(fit_lasso_2b(c1_t2, "class1",   FALSE), 3),
  PRST2_lay   = round(fit_lasso_2b(c1_t2, "class1_l", FALSE), 3),
  PRST3_pres  = round(fit_lasso_2b(c1_t3, "class1_2", TRUE), 3),
  PRST3_cnt   = round(fit_lasso_2b(c1_t3, "class1",   FALSE), 3),
  PRST3_lay   = round(fit_lasso_2b(c1_t3, "class1_l", FALSE), 3),
  stringsAsFactors = FALSE
)
wb_2b <- createWorkbook()
addWorksheet(wb_2b, "All_Classes_2b")
writeData(wb_2b, "All_Classes_2b", sens_2b_all)
addWorksheet(wb_2b, "Class1_PRS_Strata_2b")
writeData(wb_2b, "Class1_PRS_Strata_2b", sens_2b_c1_prs)
saveWorkbook(wb_2b, file.path(OUT_DIR, "tables", "lasso_2b_sensitivity_comparison.xlsx"), overwrite = TRUE)

# ------------------------------------------------------------------------------
# Render Figure 3B Heatmap (Single aligned 4-block pheatmap clustered on Total)
# ------------------------------------------------------------------------------
mat_val <- f3b_fix$mat
hc_total <- hclust(dist(mat_val[, 1:3]))

# Clamp color scale cleanly to [-0.15, 0.15] while displaying exact un-clamped numbers
mat_col <- pmax(pmin(mat_val, 0.15), -0.15)
fmt_nums <- apply(mat_val, 2, function(x) {
  s <- sprintf("%.3f", round(x, 3))
  s[s == "-0.000"] <- "0.000"
  s
})
rownames(fmt_nums) <- rownames(mat_val)

custom_colors <- colorRampPalette(c("#4A74FF", "#FFFFE0", "#EE3B3B"))(60)
breaks_seq <- seq(-0.15, 0.15, length.out = 61)

make_fig3b_grob <- function() {
  ph <- pheatmap(
    mat_col,
    color = custom_colors,
    breaks = breaks_seq,
    cluster_rows = hc_total,
    cluster_cols = FALSE,
    gaps_col = c(3, 6, 9),
    display_numbers = fmt_nums,
    number_color = "black",
    fontsize_number = 7.5,
    fontsize_row = 9.5,
    fontsize_col = 9.5,
    angle_col = 315,
    labels_col = rep(c("presence", "count", "layer"), 4),
    border_color = "grey65",
    legend_breaks = c(-0.15, -0.10, -0.05, 0, 0.05, 0.10, 0.15),
    legend_labels = c("-0.15", "-0.1", "-0.05", "0", "0.05", "0.1", "0.15"),
    silent = TRUE
  )
  gt <- ph$gtable
  # Add block headers ("Total", "PRS T1", "PRS T2", "PRS T3") cleanly above matrix viewport
  mat_idx <- which(gt$layout$name == "matrix")
  mat_t   <- gt$layout$t[mat_idx]
  mat_l   <- gt$layout$l[mat_idx]
  gt <- gtable::gtable_add_rows(gt, heights = unit(0.75, "cm"), pos = mat_t - 1)
  xs <- c(1.5, 4.75, 8.0, 11.25) / 12.75
  hdr_grob <- gTree(children = gList(
    textGrob("Total",  x = unit(xs[1], "npc"), y = unit(0.45, "npc"), gp = gpar(fontsize = 10.5, fontface = "bold")),
    textGrob("PRS T1", x = unit(xs[2], "npc"), y = unit(0.45, "npc"), gp = gpar(fontsize = 10.5, fontface = "bold")),
    textGrob("PRS T2", x = unit(xs[3], "npc"), y = unit(0.45, "npc"), gp = gpar(fontsize = 10.5, fontface = "bold")),
    textGrob("PRS T3", x = unit(xs[4], "npc"), y = unit(0.45, "npc"), gp = gpar(fontsize = 10.5, fontface = "bold"))
  ))
  gt <- gtable::gtable_add_grob(gt, hdr_grob, t = mat_t, l = mat_l, b = mat_t, r = mat_l, name = "block_headers")
  # Add generous top & bottom padding so headers, 0.15 legend tick, and rotated "presence" labels never clip
  gt <- gtable::gtable_add_rows(gt, heights = unit(0.45, "cm"), pos = 0)
  gt <- gtable::gtable_add_rows(gt, heights = unit(0.65, "cm"), pos = -1)
  gt
}

gt_3b <- make_fig3b_grob()

png(file.path(OUT_DIR, "plots", "Figure_3B_lasso_heatmap.png"), width = 2850, height = 2500, res = 300)
grid.newpage()
pushViewport(viewport(width = 0.96, height = 0.93))
grid.draw(gt_3b)
popViewport()
dev.off()
pdf(file.path(OUT_DIR, "plots", "Figure_3B_lasso_heatmap.pdf"), width = 9.5, height = 8.3)
grid.newpage()
pushViewport(viewport(width = 0.96, height = 0.93))
grid.draw(gt_3b)
popViewport()
dev.off()

# Combined Figure 3 (Panel A + Panel B)
draw_fig3_combined <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(2, 1, heights = unit(c(0.37, 0.63), "npc"))))
  # Panel A
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1))
  grid.text("A", x = unit(0.02, "npc"), y = unit(0.95, "npc"), just = c("left", "top"),
            gp = gpar(fontsize = 15, fontface = "bold"))
  pushViewport(viewport(x = 0.52, y = 0.48, width = 0.94, height = 0.92))
  grid.draw(p_fig3a)
  popViewport()
  popViewport()
  # Panel B
  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1))
  grid.text("B", x = unit(0.02, "npc"), y = unit(0.98, "npc"), just = c("left", "top"),
            gp = gpar(fontsize = 15, fontface = "bold"))
  pushViewport(viewport(x = 0.52, y = 0.48, width = 0.94, height = 0.94))
  grid.draw(gt_3b)
  popViewport()
  popViewport()
  popViewport()
}

png(file.path(OUT_DIR, "plots", "Figure_3_combined.png"), width = 2800, height = 3500, res = 300)
draw_fig3_combined()
dev.off()
pdf(file.path(OUT_DIR, "plots", "Figure_3_combined.pdf"), width = 9.3, height = 11.7)
draw_fig3_combined()
dev.off()

# ------------------------------------------------------------------------------
# Render Supplementary Figure 8: LASSO Fitting Curves (Class 1 Presence/Count/Layer)
# ------------------------------------------------------------------------------
draw_supp_fig8 <- function() {
  par(mfrow = c(3, 2), mar = c(4.3, 4.3, 3.2, 1.5), oma = c(0.5, 0.5, 0.5, 0.5))
  m_list <- list(
    list(m = st4_fix$models_c1$presence, p1 = "A", p2 = "B", nm = "Class 1 Presence"),
    list(m = st4_fix$models_c1$count,    p1 = "C", p2 = "D", nm = "Class 1 Count"),
    list(m = st4_fix$models_c1$layer,    p1 = "E", p2 = "F", nm = "Class 1 Layer")
  )
  for (item in m_list) {
    plot(item$m$fit_path, xvar = "lambda", label = TRUE)
    title(main = paste0(item$p1, "  ", item$nm, " — Coefficient Path"), line = 2.1, adj = 0, cex.main = 1.05)
    plot(item$m$cv_fit)
    title(main = paste0(item$p2, "  ", item$nm, " — 10-Fold CV MSE"), line = 2.1, adj = 0, cex.main = 1.05)
  }
}

png(file.path(OUT_DIR, "plots", "Supp_Fig_8_lasso_fitting_class1.png"), width = 2600, height = 3000, res = 300)
draw_supp_fig8()
dev.off()
pdf(file.path(OUT_DIR, "plots", "Supp_Fig_8_lasso_fitting_class1.pdf"), width = 8.6, height = 10.0)
draw_supp_fig8()
dev.off()

cat(">>> STEP 5 PASS: PRS, LASSO (2a + 2b), Figure 3, Supp Table 4, and Supp Fig 8 exported cleanly! <<<\n")