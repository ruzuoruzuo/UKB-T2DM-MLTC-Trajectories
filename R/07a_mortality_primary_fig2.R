# ==============================================================================
# 07a_mortality_primary_fig2.R
# Multivariable logistic regression of all-cause mortality on trajectory class
# presence, count (Class 1 >=5 grouped), and highest network layer (Figure 2).
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(openxlsx)
  library(forestploter)
  library(grid)
})

if (!exists("OUT_DIR")) source("R/00_config.R")
cases_base <- readRDS(file.path(OUT_DIR, "data", "cases_baseline.rds"))
cases_fix  <- readRDS(file.path(OUT_DIR, "data", "cases_fixed.rds"))

# Prepare factor variables cleanly (reference = "0")
prep_death_df <- function(df) {
  d <- df
  d$class1_c_f   <- factor(d$class1, levels = sort(unique(na.omit(d$class1))))
  d$class1_c_ge5 <- factor(ifelse(is.na(d$class1), NA_character_,
                                  ifelse(d$class1 >= 5, ">=5", as.character(d$class1))),
                           levels = c("0", "1", "2", "3", "4", ">=5"))
  d$class1_l_f   <- factor(d$class1_l, levels = sort(unique(na.omit(d$class1_l))))
  d$class2_c_f   <- factor(d$class2, levels = sort(unique(na.omit(d$class2))))
  d$class2_l_f   <- factor(d$class2_l, levels = sort(unique(na.omit(d$class2_l))))
  d$class3_c_f   <- factor(d$class3, levels = sort(unique(na.omit(d$class3))))
  d$class3_l_f   <- factor(d$class3_l, levels = sort(unique(na.omit(d$class3_l))))
  d
}

cases_base <- prep_death_df(cases_base)
cases_fix  <- prep_death_df(cases_fix)

# Extract by explicit coefficient name (NEVER positional index!)
fit_death_block <- function(df, class_name, metric_type, var_name, terms_map) {
  fml <- as.formula(paste0("death ~ ", var_name, " + sex + age_start + ethnicity + smoking + alcohol + TDI_imp"))
  fit <- glm(fml, data = df, family = binomial)
  sm  <- summary(fit)$coefficients
  ci  <- suppressMessages(confint(fit, parm = names(terms_map)))
  if (is.null(dim(ci))) {
    ci <- matrix(ci, nrow = 1, dimnames = list(names(terms_map), c("2.5 %", "97.5 %")))
  }
  n_used <- nobs(fit)

  rows <- lapply(names(terms_map), function(tm) {
    stopifnot(tm %in% rownames(sm))
    est <- exp(coef(fit)[[tm]])
    lo  <- exp(ci[tm, 1])
    hi  <- exp(ci[tm, 2])
    pv  <- sm[tm, 4]
    data.frame(
      Class = class_name,
      Characteristics = metric_type,
      Value = terms_map[[tm]],
      Term = tm,
      N_model = n_used,
      OR = est,
      Lower = lo,
      Upper = hi,
      OR_95CI = sprintf("%.3f (%.3f-%.3f)", est, lo, hi),
      P_raw = pv,
      P_str = ifelse(pv < 0.001, "<0.001", sprintf("%.3f", pv)),
      stringsAsFactors = FALSE
    )
  })
  bind_rows(rows)
}

run_all_death_models <- function(df) {
  max_c1 <- max(df$class1, na.rm = TRUE)
  c1_split_terms <- setNames(as.character(1:max_c1), paste0("class1_c_f", 1:max_c1))

  bind_rows(
    # Class 1
    fit_death_block(df, "Class 1", "presence", "class1_2", c("class1_2" = "yes")),
    fit_death_block(df, "Class 1", "count",    "class1",   c("class1"   = "per 1")),
    fit_death_block(df, "Class 1", "count_merged", "class1_c_ge5",
                    c("class1_c_ge51" = "1", "class1_c_ge52" = "2", "class1_c_ge53" = "3",
                      "class1_c_ge54" = "4", "class1_c_ge5>=5" = ">=5")),
    fit_death_block(df, "Class 1", "count_split", "class1_c_f", c1_split_terms),
    fit_death_block(df, "Class 1", "layer",    "class1_l", c("class1_l" = "per 1")),
    fit_death_block(df, "Class 1", "layer",    "class1_l_f",
                    c("class1_l_f1" = "1", "class1_l_f2" = "2", "class1_l_f3" = "3",
                      "class1_l_f4" = "4", "class1_l_f5" = "5")),

    # Class 2
    fit_death_block(df, "Class 2", "presence", "class2_2", c("class2_2" = "yes")),
    fit_death_block(df, "Class 2", "count",    "class2",   c("class2"   = "per 1")),
    fit_death_block(df, "Class 2", "count",    "class2_c_f",
                    c("class2_c_f1" = "1", "class2_c_f2" = "2", "class2_c_f3" = "3", "class2_c_f4" = "4")),
    fit_death_block(df, "Class 2", "layer",    "class2_l", c("class2_l" = "per 1")),
    fit_death_block(df, "Class 2", "layer",    "class2_l_f",
                    c("class2_l_f1" = "1", "class2_l_f2" = "2")),

    # Class 3
    fit_death_block(df, "Class 3", "presence", "class3_2", c("class3_2" = "yes")),
    fit_death_block(df, "Class 3", "count",    "class3",   c("class3"   = "per 1")),
    fit_death_block(df, "Class 3", "count",    "class3_c_f",
                    c("class3_c_f1" = "1", "class3_c_f2" = "2")),
    fit_death_block(df, "Class 3", "layer",    "class3_l", c("class3_l" = "per 1")),
    fit_death_block(df, "Class 3", "layer",    "class3_l_f",
                    c("class3_l_f1" = "1", "class3_l_f2" = "2"))
  )
}

cat("[Step 4] Fitting Baseline & Fixed mortality models (profile likelihood 95% CIs)...\n")
res_base <- run_all_death_models(cases_base)
res_fix  <- run_all_death_models(cases_fix)

comp <- full_join(
  res_base %>% select(Class, Characteristics, Value, N_base = N_model, OR_base = OR, Lower_base = Lower, Upper_base = Upper, OR_95CI_base = OR_95CI, P_base = P_str),
  res_fix  %>% select(Class, Characteristics, Value, N_fix  = N_model, OR_fix  = OR, Lower_fix  = Lower, Upper_fix  = Upper, OR_95CI_fix  = OR_95CI, P_fix  = P_str),
  by = c("Class", "Characteristics", "Value")
) %>%
  mutate(OR_diff = OR_fix - OR_base)

# ------------------------------------------------------------------------------
# Negative-Control & Target-Value Hard Assertions
# ------------------------------------------------------------------------------
get_or <- function(df, cl, ch, val) df$OR[df$Class == cl & df$Characteristics == ch & df$Value == val]

# Negative controls MUST have ZERO drift
nc_c2_pres <- abs(get_or(res_fix, "Class 2", "presence", "yes") - get_or(res_base, "Class 2", "presence", "yes"))
nc_c2_cnt  <- max(abs(res_fix$OR[res_fix$Class == "Class 2" & res_fix$Characteristics == "count"] -
                      res_base$OR[res_base$Class == "Class 2" & res_base$Characteristics == "count"]))
nc_c3_all  <- max(abs(res_fix$OR[res_fix$Class == "Class 3"] - res_base$OR[res_base$Class == "Class 3"]))
stopifnot(nc_c2_pres < 1e-10, nc_c2_cnt < 1e-10, nc_c3_all < 1e-10)

# Positive check anchors on fixed results
stopifnot(round(get_or(res_fix, "Class 1", "presence", "yes"), 3) == 3.132)
stopifnot(round(get_or(res_fix, "Class 1", "count_merged", ">=5"), 3) == 13.385)
stopifnot(round(get_or(res_fix, "Class 1", "layer", "5"), 3) == 11.118)
stopifnot(round(get_or(res_fix, "Class 2", "presence", "yes"), 3) == 2.538)
stopifnot(round(get_or(res_fix, "Class 2", "layer", "2"), 3) == 3.257)
stopifnot(round(get_or(res_fix, "Class 3", "presence", "yes"), 3) == 2.934)
stopifnot(round(get_or(res_fix, "Class 3", "layer", "1"), 3) == 5.211)
stopifnot(round(get_or(res_fix, "Class 3", "layer", "2"), 3) == 1.774)

cat(sprintf("[Step 4] NEGATIVE CONTROLS PASS (max diff: C2_pres=%.2e, C2_cnt=%.2e, C3_all=%.2e)\n",
            nc_c2_pres, nc_c2_cnt, nc_c3_all))
cat("[Step 4] Key Fixed Mortality ORs:\n")
print(comp %>% filter(
  (Class == "Class 1" & Value %in% c("yes", "per 1", ">=5", "5", "6", "7", "8")) |
  (Class == "Class 2" & Value %in% c("yes", "per 1", "1", "2") & Characteristics %in% c("presence", "layer")) |
  (Class == "Class 3" & Value %in% c("yes", "1", "2") & Characteristics %in% c("presence", "layer"))
) %>% select(Class, Characteristics, Value, OR_95CI_base, OR_95CI_fix, P_fix))

# ------------------------------------------------------------------------------
# Build Forest Plot Data Frames & Render Figure 2 (Both Merged >=5 and Split 1..8)
# ------------------------------------------------------------------------------
build_fig2_plot_df <- function(df_res, mode = c("merged_ge5", "split_1to8")) {
  mode <- match.arg(mode)
  if (mode == "merged_ge5") {
    row_spec <- data.frame(
      characteristics = c("presence", "count", "", "", "", "", "", "", "layer", "", "", "", "", "", ""),
      value           = c("yes", "per 1", "0 (ref.)", "1", "2", "3", "4", "≥5",
                          "per 1", "0 (ref.)", "1", "2", "3", "4", "5"),
      c1_ch           = c("presence", "count", "REF", rep("count_merged", 5), "layer", "REF", rep("layer", 5)),
      c1_val          = c("yes", "per 1", "REF", "1", "2", "3", "4", ">=5", "per 1", "REF", "1", "2", "3", "4", "5"),
      c2_ch           = c("presence", "count", "REF", rep("count", 4), NA, "layer", "REF", "layer", "layer", NA, NA, NA),
      c2_val          = c("yes", "per 1", "REF", "1", "2", "3", "4", NA, "per 1", "REF", "1", "2", NA, NA, NA),
      c3_ch           = c("presence", "count", "REF", "count", "count", NA, NA, NA, "layer", "REF", "layer", "layer", NA, NA, NA),
      c3_val          = c("yes", "per 1", "REF", "1", "2", NA, NA, NA, "per 1", "REF", "1", "2", NA, NA, NA),
      stringsAsFactors = FALSE
    )
  } else {
    row_spec <- data.frame(
      characteristics = c("presence", "count", rep("", 9), "layer", rep("", 6)),
      value           = c("yes", "per 1", "0 (ref.)", "1", "2", "3", "4", "5", "6", "7", "8",
                          "per 1", "0 (ref.)", "1", "2", "3", "4", "5"),
      c1_ch           = c("presence", "count", "REF", rep("count_split", 8), "layer", "REF", rep("layer", 5)),
      c1_val          = c("yes", "per 1", "REF", "1", "2", "3", "4", "5", "6", "7", "8", "per 1", "REF", "1", "2", "3", "4", "5"),
      c2_ch           = c("presence", "count", "REF", rep("count", 4), NA, NA, NA, NA, "layer", "REF", "layer", "layer", NA, NA, NA),
      c2_val          = c("yes", "per 1", "REF", "1", "2", "3", "4", NA, NA, NA, NA, "per 1", "REF", "1", "2", NA, NA, NA),
      c3_ch           = c("presence", "count", "REF", "count", "count", NA, NA, NA, NA, NA, NA, "layer", "REF", "layer", "layer", NA, NA, NA),
      c3_val          = c("yes", "per 1", "REF", "1", "2", NA, NA, NA, NA, NA, NA, "per 1", "REF", "1", "2", NA, NA, NA),
      stringsAsFactors = FALSE
    )
  }

  lookup_triple <- function(cl, ch_vec, val_vec) {
    est <- lo <- hi <- rep(NA_real_, length(ch_vec))
    for (i in seq_along(ch_vec)) {
      if (is.na(ch_vec[i])) next
      if (ch_vec[i] == "REF") {
        est[i] <- 1; lo[i] <- 1; hi[i] <- 1
      } else {
        hit <- df_res[df_res$Class == cl & df_res$Characteristics == ch_vec[i] & df_res$Value == val_vec[i], ]
        stopifnot(nrow(hit) == 1L)
        est[i] <- hit$OR; lo[i] <- hit$Lower; hi[i] <- hit$Upper
      }
    }
    list(est = est, lo = lo, hi = hi)
  }

  t1 <- lookup_triple("Class 1", row_spec$c1_ch, row_spec$c1_val)
  t2 <- lookup_triple("Class 2", row_spec$c2_ch, row_spec$c2_val)
  t3 <- lookup_triple("Class 3", row_spec$c3_ch, row_spec$c3_val)

  plot_tbl <- data.frame(
    characteristics = row_spec$characteristics,
    value           = row_spec$value,
    `class 1`       = paste(rep(" ", 26), collapse = " "),
    `class 2`       = paste(rep(" ", 26), collapse = " "),
    `class 3`       = paste(rep(" ", 26), collapse = " "),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  list(tbl = plot_tbl, t1 = t1, t2 = t2, t3 = t3)
}

render_fig2 <- function(obj, base_filename, xlim_vec = c(0, 23), ticks_vec = c(0, 5, 10, 15, 20), h_in = 5.2) {
  tm <- forest_theme(
    base_size = 11,
    ci_pch = 1,
    ci_lwd = 1.2,
    refline_gp = gpar(lwd = 1, lty = "dashed", col = "grey30")
  )
  p <- forest(
    obj$tbl,
    est   = list(obj$t1$est, obj$t2$est, obj$t3$est),
    lower = list(obj$t1$lo,  obj$t2$lo,  obj$t3$lo),
    upper = list(obj$t1$hi,  obj$t2$hi,  obj$t3$hi),
    ci_column = c(3, 4, 5),
    ref_line = 1,
    xlim = xlim_vec,
    ticks_at = ticks_vec,
    sizes = 0.35,
    theme = tm
  )

  png(file.path(OUT_DIR, "plots", paste0(base_filename, ".png")), width = 2850, height = round(h_in * 300), res = 300)
  grid.newpage(); plot(p)
  dev.off()

  pdf(file.path(OUT_DIR, "plots", paste0(base_filename, ".pdf")), width = 9.5, height = h_in)
  grid.newpage(); plot(p)
  dev.off()
}

fig2_merged <- build_fig2_plot_df(res_fix, "merged_ge5")
fig2_split  <- build_fig2_plot_df(res_fix, "split_1to8")

render_fig2(fig2_merged, "Figure_2_mortality_merged_ge5", xlim_vec = c(0, 23.5), ticks_vec = c(0, 5, 10, 15, 20), h_in = 5.0)
render_fig2(fig2_split,  "Figure_2_mortality_split_1to8", xlim_vec = c(0, 29.0), ticks_vec = c(0, 5, 10, 15, 20, 25), h_in = 5.8)

# Export Excel workbook
wb <- createWorkbook()
addWorksheet(wb, "Comparison_Base_vs_Fixed")
writeData(wb, "Comparison_Base_vs_Fixed", comp)
addWorksheet(wb, "Fixed_Full")
writeData(wb, "Fixed_Full", res_fix)
addWorksheet(wb, "Baseline_Full")
writeData(wb, "Baseline_Full", res_base)

# Class 1 count distribution summary (Fixed vs Baseline)
c1_dist <- full_join(
  as.data.frame(table(Value = cases_base$class1), stringsAsFactors = FALSE) %>% rename(N_base = Freq),
  as.data.frame(table(Value = cases_fix$class1),  stringsAsFactors = FALSE) %>% rename(N_fix = Freq),
  by = "Value"
)
addWorksheet(wb, "Class1_Count_Dist")
writeData(wb, "Class1_Count_Dist", c1_dist)

saveWorkbook(wb, file.path(OUT_DIR, "tables", "mortality_primary_results.xlsx"), overwrite = TRUE)
cat(">>> STEP 4 PASS: Mortality tables and Figure 2 (both merged >=5 & split 1-8) exported cleanly! <<<\n")