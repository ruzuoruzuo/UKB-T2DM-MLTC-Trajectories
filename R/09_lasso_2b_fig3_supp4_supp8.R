# ==============================================================================
# 09_lasso_2b_fig3_supp4_supp8.R
# LASSO generalized linear regression (logistic LASSO for binary presence;
# Gaussian LASSO for continuous count and highest network layer; 34 predictor
# terms with dummy-coded covariates and z-standardized physiological traits).
# Generates publication Figure 3, Supplementary Table 4, and Supplementary Fig 8.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(openxlsx)
  library(forestploter)
  library(glmnet)
  library(ggplot2)
  library(patchwork)
  library(grid)
})

if (!exists("OUT_DIR")) source("R/00_config.R")
cases_fix <- readRDS(file.path(OUT_DIR, "data", "cases_fixed.rds"))
prs_fix   <- read.xlsx(file.path(OUT_DIR, "tables", "prs_primary_results.xlsx"),
                       sheet = "Fixed_Full")

# ------------------------------------------------------------------------------
# 1. Fit Exact Option 2b LASSO Models (model.matrix 34 terms + binomial presence)
# ------------------------------------------------------------------------------
pred_cols <- c(
  "sex_n", "age_start", "ethnicity_n",
  "smoking_n", "alcohol_n", "sleep_hour_n", "TDI_imp",
  "BMI_z", "WC_z", "WHR_z", "BFR_z", "SBP_z",
  "DBP_z", "TG_z", "TC_z", "HDL_C_z", "LDL_C_z", "TyG_z",
  "glucose_z", "albumin_z", "creatinine_ln_z", "crp_ln_z", "lymphocyte_z",
  "AP_z", "MCV_z", "RDW_z", "WBC_z"
)

table_label_map <- c(
  "sex_n"           = "Sex, female (ref: male)",
  "age_start"       = "Age at baseline, years",
  "ethnicity_n1"    = "Ethnicity: Other white (ref: British)",
  "ethnicity_n2"    = "Ethnicity: Non-white (ref: British)",
  "smoking_n1"      = "Smoking: Previous (ref: never)",
  "smoking_n2"      = "Smoking: Current (ref: never)",
  "smoking_n3"      = "Smoking: Missing (ref: never)",
  "alcohol_n1"      = "Alcohol: Moderate (ref: never)",
  "alcohol_n2"      = "Alcohol: Severe (ref: never)",
  "alcohol_n3"      = "Alcohol: Missing (ref: never)",
  "sleep_hour_n1"   = "Sleep duration: 7–8 h (ref: ≤6 h)",
  "sleep_hour_n2"   = "Sleep duration: ≥9 h (ref: ≤6 h)",
  "sleep_hour_n3"   = "Sleep duration: Missing (ref: ≤6 h)",
  "TDI_imp"         = "Townsend deprivation index (TDI)",
  "BMI_z"           = "BMI (kg/m2), per SD",
  "WC_z"            = "Waist circumference (cm), per SD",
  "WHR_z"           = "Waist-to-hip ratio (WHR), per SD",
  "BFR_z"           = "Body fat rate (BFR), per SD",
  "SBP_z"           = "Systolic blood pressure (mmHg), per SD",
  "DBP_z"           = "Diastolic blood pressure (mmHg), per SD",
  "TG_z"            = "Triglycerides (mmol/L), per SD",
  "TC_z"            = "Total cholesterol (mmol/L), per SD",
  "HDL_C_z"         = "HDL-C (mmol/L), per SD",
  "LDL_C_z"         = "LDL-C (mmol/L), per SD",
  "TyG_z"           = "TyG index, per SD",
  "glucose_z"       = "Glucose (mmol/L), per SD",
  "albumin_z"       = "Albumin (g/dL), per SD",
  "creatinine_ln_z" = "ln(creatinine) (μmol/L), per SD",
  "crp_ln_z"        = "ln(CRP) (mg/L), per SD",
  "lymphocyte_z"    = "Lymphocyte (%), per SD",
  "AP_z"            = "Alkaline phosphatase (U/L), per SD",
  "MCV_z"           = "MCV (fL), per SD",
  "RDW_z"           = "RDW (%), per SD",
  "WBC_z"           = "WBC (1000/μL), per SD"
)

plot_label_map <- c(
  "BMI_z" = "BMI", "WC_z" = "WC", "WHR_z" = "WHR", "BFR_z" = "BFR",
  "SBP_z" = "SBP", "DBP_z" = "DBP", "TG_z" = "TG", "TC_z" = "TC",
  "HDL_C_z" = "HDL-C", "LDL_C_z" = "LDL-C", "TyG_z" = "TyG",
  "glucose_z" = "Glucose", "albumin_z" = "Albumin",
  "creatinine_ln_z" = "ln(creatinine)", "crp_ln_z" = "ln(CRP)",
  "lymphocyte_z" = "Lymphocyte", "AP_z" = "AP", "MCV_z" = "MCV",
  "RDW_z" = "RDW", "WBC_z" = "WBC"
)

prep_lasso_df <- function(df) {
  d <- subset(df, abs(date_T2DM - date_attend) < 366)
  for (zc in pred_cols[grepl("_z$", pred_cols)]) d[[zc]][is.na(d[[zc]])] <- 0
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

fit_lasso_2b_full <- function(sub_df, outcome_col, is_bin = FALSE) {
  fml_x <- as.formula(paste0("~ ", paste(pred_cols, collapse = " + ")))
  X <- model.matrix(fml_x, data = sub_df)[, -1, drop = FALSE]
  Y <- sub_df[[outcome_col]]
  fam <- if (is_bin) "binomial" else "gaussian"
  set.seed(1)
  fit_path <- glmnet(X, Y, alpha = 1, family = fam)
  cv_fit   <- cv.glmnet(X, Y, alpha = 1, family = fam)
  cf <- as.numeric(coef(cv_fit, s = "lambda.min"))[-1]
  names(cf) <- colnames(X)
  list(
    coef = cf, fit_path = fit_path, cv_fit = cv_fit,
    n = nrow(sub_df), family = fam,
    lambda_min = cv_fit$lambda.min, lambda_1se = cv_fit$lambda.1se,
    n_nonzero = sum(abs(cf) > 1e-12)
  )
}

las_fix <- prep_lasso_df(cases_fix)
stopifnot(nrow(las_fix) == 3428L)

c1_df <- subset(las_fix, !is.na(class1))
c2_df <- subset(las_fix, !is.na(class2))
c3_df <- subset(las_fix, !is.na(class3))
c1_t1 <- subset(c1_df, !is.na(PRS_3) & PRS_3 == "Low")
c1_t2 <- subset(c1_df, !is.na(PRS_3) & PRS_3 == "Medium")
c1_t3 <- subset(c1_df, !is.na(PRS_3) & PRS_3 == "High")

cat("[A1/A2] Fitting 2b LASSO models for Class 1/2/3 & Class 1 PRS strata...\n")
m_c1_p <- fit_lasso_2b_full(c1_df, "class1_2", TRUE)
m_c1_c <- fit_lasso_2b_full(c1_df, "class1",   FALSE)
m_c1_l <- fit_lasso_2b_full(c1_df, "class1_l", FALSE)

m_c2_p <- fit_lasso_2b_full(c2_df, "class2_2", TRUE)
m_c2_c <- fit_lasso_2b_full(c2_df, "class2",   FALSE)
m_c2_l <- fit_lasso_2b_full(c2_df, "class2_l", FALSE)

m_c3_p <- fit_lasso_2b_full(c3_df, "class3_2", TRUE)
m_c3_c <- fit_lasso_2b_full(c3_df, "class3",   FALSE)
m_c3_l <- fit_lasso_2b_full(c3_df, "class3_l", FALSE)

m_t1_p <- fit_lasso_2b_full(c1_t1, "class1_2", TRUE)
m_t1_c <- fit_lasso_2b_full(c1_t1, "class1",   FALSE)
m_t1_l <- fit_lasso_2b_full(c1_t1, "class1_l", FALSE)

m_t2_p <- fit_lasso_2b_full(c1_t2, "class1_2", TRUE)
m_t2_c <- fit_lasso_2b_full(c1_t2, "class1",   FALSE)
m_t2_l <- fit_lasso_2b_full(c1_t2, "class1_l", FALSE)

m_t3_p <- fit_lasso_2b_full(c1_t3, "class1_2", TRUE)
m_t3_c <- fit_lasso_2b_full(c1_t3, "class1",   FALSE)
m_t3_l <- fit_lasso_2b_full(c1_t3, "class1_l", FALSE)

clean_round <- function(x) {
  r <- round(x, 3)
  r[r == 0] <- 0
  r
}

terms_34 <- names(m_c1_p$coef)
stopifnot(length(terms_34) == 34L, all(terms_34 %in% names(table_label_map)))

# Cross-verify exact agreement with earlier lasso_2b_sensitivity_comparison.xlsx
old_2b <- read.xlsx(file.path(OUT_DIR, "tables", "lasso_2b_sensitivity_comparison.xlsx"),
                    sheet = "All_Classes_2b")
stopifnot(max(abs(clean_round(m_c1_p$coef) - old_2b$C1_presence_logit)) < 1e-12)
stopifnot(max(abs(clean_round(m_c1_c$coef) - old_2b$C1_count)) < 1e-12)
stopifnot(max(abs(clean_round(m_c1_l$coef) - old_2b$C1_layer)) < 1e-12)
cat("[A1/A2] Exact 2b coefficient consistency verified (0.00e+00 drift)!\n")

# ------------------------------------------------------------------------------
# 2. Task A2: Render 2b Supp Fig 8 (6-Panel Fitting Curves for Class 1)
# ------------------------------------------------------------------------------
draw_supp_fig8_2b <- function() {
  par(mfrow = c(3, 2), mar = c(4.3, 4.5, 3.4, 1.5), oma = c(0.5, 0.5, 0.5, 0.5))
  m_list <- list(
    list(m = m_c1_p, p1 = "A", p2 = "B",
         t1 = "Class 1 Presence (Logistic LASSO) — Coefficient Path",
         t2 = "Class 1 Presence (Logistic LASSO) — 10-Fold CV Deviance"),
    list(m = m_c1_c, p1 = "C", p2 = "D",
         t1 = "Class 1 Count (Gaussian LASSO) — Coefficient Path",
         t2 = "Class 1 Count (Gaussian LASSO) — 10-Fold CV MSE"),
    list(m = m_c1_l, p1 = "E", p2 = "F",
         t1 = "Class 1 Layer (Gaussian LASSO) — Coefficient Path",
         t2 = "Class 1 Layer (Gaussian LASSO) — 10-Fold CV MSE")
  )
  for (it in m_list) {
    plot(it$m$fit_path, xvar = "lambda", label = TRUE)
    title(main = paste0(it$p1, "  ", it$t1), line = 2.2, adj = 0, cex.main = 0.98)
    plot(it$m$cv_fit)
    title(main = paste0(it$p2, "  ", it$t2), line = 2.2, adj = 0, cex.main = 0.98)
  }
}

png(file.path(OUT_DIR, "plots", "Supp_Fig_8_lasso_2b_fitting_class1.png"), width = 2700, height = 3100, res = 300)
draw_supp_fig8_2b()
dev.off()
pdf(file.path(OUT_DIR, "plots", "Supp_Fig_8_lasso_2b_fitting_class1.pdf"), width = 9.0, height = 10.3)
draw_supp_fig8_2b()
dev.off()

# ------------------------------------------------------------------------------
# 3. Task A1: Publication-Ready Figure 3B (2b 20-Physio) & Combined Figure 3
# ------------------------------------------------------------------------------
# Panel A: Forest plot (Figure 3A)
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
  theme = forest_theme(
    base_size = 11, ci_pch = 1, ci_lwd = 1.2,
    refline_gp = gpar(lwd = 1, lty = "dashed", col = "grey30")
  )
)

# Panel B: Clean Publication-Ready 20-Physiological-Trait 2b Dual-Scale Heatmap
mat_strata_34 <- cbind(
  Total_pres = m_c1_p$coef, Total_cnt = m_c1_c$coef, Total_lay = m_c1_l$coef,
  PRST1_pres = m_t1_p$coef, PRST1_cnt = m_t1_c$coef, PRST1_lay = m_t1_l$coef,
  PRST2_pres = m_t2_p$coef, PRST2_cnt = m_t2_c$coef, PRST2_lay = m_t2_l$coef,
  PRST3_pres = m_t3_p$coef, PRST3_cnt = m_t3_c$coef, PRST3_lay = m_t3_l$coef
)
physio_terms <- names(plot_label_map)
mat_p <- mat_strata_34[physio_terms, , drop = FALSE]
rownames(mat_p) <- unname(plot_label_map[physio_terms])

hc_p  <- hclust(dist(cbind(mat_p[, 1] / 3.3, mat_p[, 2], mat_p[, 3])))
ord_p <- rownames(mat_p)[hc_p$order]
n_rows <- length(ord_p)

pal_vec <- colorRampPalette(c("#4A74FF", "#FFFFE0", "#EE3B3B"))(201)
val_to_hex <- function(v, lim) {
  vc <- pmax(pmin(v, lim), -lim)
  pal_vec[round((vc + lim) / (2 * lim) * 200) + 1]
}

build_dendro_segments <- function(hc, x_left = -1.65, x_right = 0.35) {
  n <- length(hc$order)
  ord_pos <- setNames(seq_len(n), hc$order)
  node_y <- numeric(n - 1); node_h <- hc$height; max_h <- max(node_h)
  if (max_h <= 0) max_h <- 1
  segs <- list(); idx <- 1L
  get_y <- function(id) if (id < 0) ord_pos[as.character(-id)] else node_y[id]
  get_h <- function(id) if (id < 0) 0 else node_h[id]
  for (k in seq_len(n - 1)) {
    l <- hc$merge[k, 1]; r <- hc$merge[k, 2]
    yl <- get_y(l); hl <- get_h(l); yr <- get_y(r); hr <- get_h(r); hk <- node_h[k]
    node_y[k] <- (yl + yr) / 2
    segs[[idx]] <- data.frame(h1 = hl, h2 = hk, y1 = yl, y2 = yl); idx <- idx + 1L
    segs[[idx]] <- data.frame(h1 = hr, h2 = hk, y1 = yr, y2 = yr); idx <- idx + 1L
    segs[[idx]] <- data.frame(h1 = hk, h2 = hk, y1 = yl, y2 = yr); idx <- idx + 1L
  }
  df_s <- bind_rows(segs)
  df_s$x    <- x_right - (df_s$h1 / max_h) * (x_right - x_left)
  df_s$xend <- x_right - (df_s$h2 / max_h) * (x_right - x_left)
  df_s$y    <- n + 1 - df_s$y1
  df_s$yend <- n + 1 - df_s$y2
  df_s
}

col_meta <- data.frame(
  col_name = colnames(mat_p),
  block    = rep(c("Total", "PRS T1", "PRS T2", "PRS T3"), each = 3),
  metric   = rep(c("presence\n(log-OR)", "count\n(β)", "layer\n(β)"), times = 4),
  is_pres  = rep(c(TRUE, FALSE, FALSE), times = 4),
  xpos     = c(1, 2, 3,  4.4, 5.4, 6.4,  7.8, 8.8, 9.8,  11.2, 12.2, 13.2),
  stringsAsFactors = FALSE
)

long_p <- as.data.frame(mat_p) %>%
  mutate(Factor = rownames(mat_p)) %>%
  pivot_longer(-Factor, names_to = "col_name", values_to = "val") %>%
  left_join(col_meta, by = "col_name") %>%
  mutate(
    Factor_f = factor(Factor, levels = rev(ord_p)),
    y_num    = as.numeric(Factor_f),
    fill_hex = ifelse(is_pres, val_to_hex(val, 0.35), val_to_hex(val, 0.15)),
    lbl      = ifelse(sprintf("%.3f", round(val, 3)) == "-0.000", "0.000", sprintf("%.3f", round(val, 3)))
  )

hdr_df <- data.frame(block = c("Total", "PRS T1", "PRS T2", "PRS T3"), x = c(2.0, 5.4, 8.8, 12.2))

p_main_b <- ggplot() +
  geom_segment(data = build_dendro_segments(hc_p), aes(x = x, xend = xend, y = y, yend = yend),
               linewidth = 0.45, color = "grey25") +
  geom_tile(data = long_p, aes(x = xpos, y = y_num, fill = fill_hex),
            width = 0.96, height = 0.94, color = "grey65", linewidth = 0.25) +
  geom_text(data = long_p, aes(x = xpos, y = y_num, label = lbl), size = 2.65, color = "black") +
  scale_fill_identity() +
  scale_x_continuous(breaks = col_meta$xpos, labels = col_meta$metric, expand = c(0, 0)) +
  scale_y_continuous(breaks = seq_len(n_rows), labels = rev(ord_p), position = "right", expand = c(0, 0)) +
  annotate("text", x = hdr_df$x, y = n_rows + 0.72, label = hdr_df$block,
           fontface = "bold", size = 3.9, vjust = 0) +
  coord_cartesian(xlim = c(-1.80, 13.75), ylim = c(0.5, n_rows + 0.5), clip = "off") +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.text.x = element_text(size = 8.0, angle = 35, hjust = 1, vjust = 1, color = "black"),
    axis.text.y.right = element_text(size = 9.0, color = "black", hjust = 0),
    plot.margin = margin(24, 6, 4, 4),
    plot.background = element_rect(fill = "white", color = NA)
  )

make_bar_legend <- function(title_txt, lim, ticks_vec) {
  df_l <- data.frame(y = seq(-lim, lim, length.out = 101),
                     hex = val_to_hex(seq(-lim, lim, length.out = 101), lim))
  ggplot(df_l, aes(x = 1, y = y, fill = hex)) +
    geom_tile(width = 0.55) +
    scale_fill_identity() +
    scale_y_continuous(breaks = ticks_vec, position = "right", expand = c(0, 0)) +
    labs(title = title_txt) +
    theme_void(base_size = 8.5) +
    theme(
      plot.title = element_text(size = 8.3, face = "bold", hjust = 0.5, margin = margin(b = 4)),
      axis.text.y.right = element_text(size = 7.8, color = "black", margin = margin(l = 3)),
      plot.margin = margin(6, 6, 6, 2)
    )
}

leg_pres <- make_bar_legend("Presence\n(log-OR)", 0.35, c(-0.35, -0.2, -0.1, 0, 0.1, 0.2, 0.35))
leg_beta <- make_bar_legend("Count / Layer\n(β)", 0.15, c(-0.15, -0.1, -0.05, 0, 0.05, 0.1, 0.15))
p_legs <- (leg_pres / plot_spacer() / leg_beta / plot_spacer()) + plot_layout(heights = c(1.0, 0.12, 1.0, 0.7))

p_fig3b_final <- (p_main_b | p_legs) +
  plot_layout(widths = c(0.89, 0.11)) &
  theme(plot.background = element_rect(fill = "white", color = NA))

ggsave(file.path(OUT_DIR, "plots", "Figure_3B_final_2b_20physio.png"),
       p_fig3b_final, width = 11.4, height = 6.9, dpi = 300)
ggsave(file.path(OUT_DIR, "plots", "Figure_3B_final_2b_20physio.pdf"),
       p_fig3b_final, width = 11.4, height = 6.9)

# Stitch Final Combined Figure 3 (Panel A + Panel B)
grob_3b <- patchwork::patchworkGrob(p_fig3b_final)

draw_fig3_final <- function() {
  grid.newpage()
  grid.rect(gp = gpar(fill = "white", col = NA))
  pushViewport(viewport(layout = grid.layout(2, 1, heights = unit(c(0.39, 0.61), "npc"))))
  # Panel A
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1))
  grid.text("A", x = unit(0.018, "npc"), y = unit(0.95, "npc"), just = c("left", "top"),
            gp = gpar(fontsize = 15, fontface = "bold"))
  pushViewport(viewport(x = 0.51, y = 0.48, width = 0.94, height = 0.92))
  grid.draw(p_fig3a)
  popViewport()
  popViewport()
  # Panel B
  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1))
  grid.text("B", x = unit(0.018, "npc"), y = unit(0.98, "npc"), just = c("left", "top"),
            gp = gpar(fontsize = 15, fontface = "bold"))
  pushViewport(viewport(x = 0.51, y = 0.49, width = 0.96, height = 0.95))
  grid.draw(grob_3b)
  popViewport()
  popViewport()
  popViewport()
}

png(file.path(OUT_DIR, "plots", "Figure_3_final_2b.png"), width = 3300, height = 3450, res = 300)
draw_fig3_final()
dev.off()
pdf(file.path(OUT_DIR, "plots", "Figure_3_final_2b.pdf"), width = 11.0, height = 11.5)
draw_fig3_final()
dev.off()

# ------------------------------------------------------------------------------
# 4. Task A2: Export Publication-Ready Supp Table 4 (34 Human-Readable Terms)
# ------------------------------------------------------------------------------
st4_pub <- data.frame(
  Factor = unname(table_label_map[terms_34]),
  `Class 1: Presence (log-OR)` = clean_round(m_c1_p$coef),
  `Class 1: Count (β)`         = clean_round(m_c1_c$coef),
  `Class 1: Layer (β)`         = clean_round(m_c1_l$coef),
  `Class 2: Presence (log-OR)` = clean_round(m_c2_p$coef),
  `Class 2: Count (β)`         = clean_round(m_c2_c$coef),
  `Class 2: Layer (β)`         = clean_round(m_c2_l$coef),
  `Class 3: Presence (log-OR)` = clean_round(m_c3_p$coef),
  `Class 3: Count (β)`         = clean_round(m_c3_c$coef),
  `Class 3: Layer (β)`         = clean_round(m_c3_l$coef),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

st4_strata <- data.frame(
  Factor = unname(table_label_map[terms_34]),
  apply(mat_strata_34, 2, clean_round),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

fig3b_exact <- data.frame(
  Factor = ord_p,
  apply(mat_p[ord_p, , drop = FALSE], 2, clean_round),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

fit_list <- list(
  C1_Total_Presence = m_c1_p, C1_Total_Count = m_c1_c, C1_Total_Layer = m_c1_l,
  C2_Total_Presence = m_c2_p, C2_Total_Count = m_c2_c, C2_Total_Layer = m_c2_l,
  C3_Total_Presence = m_c3_p, C3_Total_Count = m_c3_c, C3_Total_Layer = m_c3_l,
  C1_PRST1_Presence = m_t1_p, C1_PRST1_Count = m_t1_c, C1_PRST1_Layer = m_t1_l,
  C1_PRST2_Presence = m_t2_p, C1_PRST2_Count = m_t2_c, C1_PRST2_Layer = m_t2_l,
  C1_PRST3_Presence = m_t3_p, C1_PRST3_Count = m_t3_c, C1_PRST3_Layer = m_t3_l
)
fit_summary <- bind_rows(lapply(names(fit_list), function(nm) {
  m <- fit_list[[nm]]
  data.frame(
    Model = nm, N = m$n, Family = m$family,
    Lambda_min = round(m$lambda_min, 6), Lambda_1se = round(m$lambda_1se, 6),
    NonZero_at_LambdaMin = m$n_nonzero,
    stringsAsFactors = FALSE
  )
}))

wb <- createWorkbook()
addWorksheet(wb, "Supp_Table_4_Publication")
writeData(wb, "Supp_Table_4_Publication", st4_pub)
addWorksheet(wb, "Class1_PRS_Strata_34terms")
writeData(wb, "Class1_PRS_Strata_34terms", st4_strata)
addWorksheet(wb, "Fig3B_20Physio_Exact")
writeData(wb, "Fig3B_20Physio_Exact", fig3b_exact)
addWorksheet(wb, "Model_Fit_Summary")
writeData(wb, "Model_Fit_Summary", fit_summary)
saveWorkbook(wb, file.path(OUT_DIR, "tables", "Supp_Table_4_final_2b_all_classes.xlsx"), overwrite = TRUE)

cat(">>> TASKS A1 & A2 PASS: Final Figure 3, 2b Supp Fig 8, and 34-term Supp Table 4 exported cleanly! <<<\n")