# ==============================================================================
# 06b_trajectory_distributions_and_overlap.R
# Regenerate Supplementary Figures 4-7 (presence bar chart, overall & subgroup
# Venn diagrams in joint-eligible cohort n = 9,453, class-specific count/layer
# distributions).
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(openxlsx)
  library(grid)
})

if (!exists("OUT_DIR")) source("R/00_config.R")
cases_fix  <- readRDS(file.path(OUT_DIR, "data", "cases_fixed.rds"))
cases_base <- readRDS(file.path(OUT_DIR, "data", "cases_baseline.rds"))

# ------------------------------------------------------------------------------
# 1. Helper to compute Supp Fig 4 (Presence bar) & Supp Fig 5/6 (Venn 8 regions)
# ------------------------------------------------------------------------------
subgroup_defs <- list(
  list(label = "Total",           fn = function(d) rep(TRUE, nrow(d))),
  list(label = "Male",            fn = function(d) d$sex == "Male"),
  list(label = "Female",          fn = function(d) d$sex == "Female"),
  list(label = "<60 years",       fn = function(d) d$age_start < 60),
  list(label = ">=60 years",      fn = function(d) d$age_start >= 60),
  list(label = "BMI < 24 kg/m2",  fn = function(d) !is.na(d$BMI) & d$BMI < 24),
  list(label = "BMI >= 24 kg/m2", fn = function(d) !is.na(d$BMI) & d$BMI >= 24),
  list(label = "PRS T1",          fn = function(d) !is.na(d$PRS_3) & d$PRS_3 == "Low"),
  list(label = "PRS T2",          fn = function(d) !is.na(d$PRS_3) & d$PRS_3 == "Medium"),
  list(label = "PRS T3",          fn = function(d) !is.na(d$PRS_3) & d$PRS_3 == "High")
)

compute_venn_and_presence <- function(df) {
  a <- subset(df, !is.na(class1) & !is.na(class2) & !is.na(class3))
  venn_rows <- list()
  pres_rows <- list()
  for (sg in subgroup_defs) {
    sub <- a[sg$fn(a), , drop = FALSE]
    N <- nrow(sub)
    c1 <- sub$class1_2 == 1
    c2 <- sub$class2_2 == 1
    c3 <- sub$class3_2 == 1
    n_none  <- sum(!c1 & !c2 & !c3)
    n_1     <- sum( c1 & !c2 & !c3)
    n_2     <- sum(!c1 &  c2 & !c3)
    n_3     <- sum(!c1 & !c2 &  c3)
    n_12    <- sum( c1 &  c2 & !c3)
    n_13    <- sum( c1 & !c2 &  c3)
    n_23    <- sum(!c1 &  c2 &  c3)
    n_123   <- sum( c1 &  c2 &  c3)
    tot_1   <- sum(c1)
    tot_2   <- sum(c2)
    tot_3   <- sum(c3)

    # Strict internal consistency assertions
    stopifnot(n_none + n_1 + n_2 + n_3 + n_12 + n_13 + n_23 + n_123 == N)
    stopifnot(n_1 + n_12 + n_13 + n_123 == tot_1)
    stopifnot(n_2 + n_12 + n_23 + n_123 == tot_2)
    stopifnot(n_3 + n_13 + n_23 + n_123 == tot_3)

    venn_rows[[sg$label]] <- data.frame(
      Group = sg$label, Denom_N = N,
      only_C1 = n_1, only_C2 = n_2, only_C3 = n_3,
      C1_C2 = n_12, C1_C3 = n_13, C2_C3 = n_23, C1_C2_C3 = n_123,
      No_New_Onset = n_none,
      C1_Total = tot_1, C1_Pct = round(tot_1 / N * 100, 2),
      C2_Total = tot_2, C2_Pct = round(tot_2 / N * 100, 2),
      C3_Total = tot_3, C3_Pct = round(tot_3 / N * 100, 2),
      stringsAsFactors = FALSE
    )
    pres_rows[[sg$label]] <- data.frame(
      group = rep(sg$label, 3),
      class = c("1", "2", "3"),
      n = c(tot_1, tot_2, tot_3),
      denom = rep(N, 3),
      percent = c(tot_1 / N, tot_2 / N, tot_3 / N),
      stringsAsFactors = FALSE
    )
  }
  list(venn = bind_rows(venn_rows), pres = bind_rows(pres_rows))
}

res_fix  <- compute_venn_and_presence(cases_fix)
res_base <- compute_venn_and_presence(cases_base)

# Hard assertions on fixed total numbers
tot_fix <- res_fix$venn[res_fix$venn$Group == "Total", ]
stopifnot(tot_fix$Denom_N == 9453L)
stopifnot(tot_fix$C1_Total == 6787L, tot_fix$C2_Total == 2141L, tot_fix$C3_Total == 485L)
cat(sprintf("[Step 3] Venn Total (Fixed): N=%d | C1=%d (%.2f%%), C2=%d (%.2f%%), C3=%d (%.2f%%), None=%d\n",
            tot_fix$Denom_N, tot_fix$C1_Total, tot_fix$C1_Pct,
            tot_fix$C2_Total, tot_fix$C2_Pct, tot_fix$C3_Total, tot_fix$C3_Pct, tot_fix$No_New_Onset))

# ------------------------------------------------------------------------------
# 2. Supplementary Figure 4: Grouped Horizontal Bar Chart (Matches Fin1 p.15)
# ------------------------------------------------------------------------------
df_sf4 <- res_fix$pres
grp_levels <- c("Total", "Male", "Female", "<60 years", ">=60 years",
                "BMI < 24 kg/m2", "BMI >= 24 kg/m2", "PRS T1", "PRS T2", "PRS T3")
df_sf4$group <- factor(df_sf4$group, levels = rev(grp_levels))
df_sf4$class <- factor(df_sf4$class, levels = c("3", "2", "1"))
df_sf4$label <- sprintf("%d (%.2f%%)", df_sf4$n, df_sf4$percent * 100)

p_sf4 <- ggplot(df_sf4, aes(y = group, x = n, fill = class)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.85), width = 0.8) +
  scale_fill_manual(
    values = c("3" = "#8B2BE2", "2" = "#D2B48C", "1" = "#A52A2A"),
    breaks = c("3", "2", "1"),
    name = "class"
  ) +
  geom_text(
    aes(label = label),
    position = position_dodge(width = 0.85),
    vjust = 0.5, hjust = -0.08, size = 3.0, color = "black"
  ) +
  scale_x_continuous(limits = c(0, 8400), breaks = seq(0, 8000, by = 2000), expand = c(0.01, 0)) +
  labs(x = "N", y = "Group") +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text = element_text(color = "grey20", size = 10),
    axis.title = element_text(color = "black", size = 11),
    legend.position = "right",
    plot.background = element_rect(fill = "white", color = NA)
  )

ggsave(file.path(OUT_DIR, "plots", "Supp_Fig_4_presence_bar.png"), p_sf4, width = 9.0, height = 6.2, dpi = 300)
ggsave(file.path(OUT_DIR, "plots", "Supp_Fig_4_presence_bar.pdf"), p_sf4, width = 9.0, height = 6.2)

# ------------------------------------------------------------------------------
# 3. Supplementary Figures 5 & 6: Publication-Grade 3-Circle Venn Diagrams
#    Zero hardcoding; exact translucent overlap on lightyellow canvas
# ------------------------------------------------------------------------------
make_circle_df <- function(cx, cy, r = 0.85, n = 360) {
  theta <- seq(0, 2 * pi, length.out = n)
  data.frame(x = cx + r * cos(theta), y = cy + r * sin(theta))
}

draw_venn3 <- function(row_df, title_txt = NULL, num_size = 6.5, cat_size = 6.0, bottom_size = 5.0, title_size = 5.0) {
  c1_poly <- make_circle_df(-0.45,  0.26, 0.85)
  c2_poly <- make_circle_df( 0.45,  0.26, 0.85)
  c3_poly <- make_circle_df( 0.00, -0.44, 0.85)

  num_df <- data.frame(
    x = c(-0.78,  0.78,  0.00,  0.00, -0.50,  0.50,  0.00),
    y = c( 0.40,  0.40, -0.86,  0.58, -0.22, -0.22,  0.04),
    lbl = as.character(c(
      row_df$only_C1, row_df$only_C2, row_df$only_C3,
      row_df$C1_C2, row_df$C1_C3, row_df$C2_C3, row_df$C1_C2_C3
    ))
  )

  p <- ggplot() +
    geom_polygon(data = c1_poly, aes(x, y), fill = "#FF2A2A", alpha = 0.50, color = NA) +
    geom_polygon(data = c2_poly, aes(x, y), fill = "#1BFF1B", alpha = 0.50, color = NA) +
    geom_polygon(data = c3_poly, aes(x, y), fill = "#2A4DFF", alpha = 0.50, color = NA) +
    geom_path(data = c1_poly, aes(x, y), color = "black", linewidth = 0.55) +
    geom_path(data = c2_poly, aes(x, y), color = "black", linewidth = 0.55) +
    geom_path(data = c3_poly, aes(x, y), color = "black", linewidth = 0.55) +
    geom_text(data = num_df, aes(x, y, label = lbl), size = num_size, family = "serif", color = "black") +
    annotate("text", x = -0.96, y =  1.18, label = "class 1", size = cat_size, family = "serif", color = "black") +
    annotate("text", x =  0.96, y =  1.18, label = "class 2", size = cat_size, family = "serif", color = "black") +
    annotate("text", x =  0.00, y = -1.42, label = "class 3", size = cat_size, family = "serif", color = "black") +
    annotate("text", x =  0.00, y = -1.68,
             label = sprintf("no new onset disease in any class: %d", row_df$No_New_Onset),
             size = bottom_size, family = "serif", color = "black") +
    coord_fixed(xlim = c(-1.45, 1.45), ylim = c(-1.82, if (is.null(title_txt)) 1.32 else 1.46), expand = FALSE) +
    theme_void() +
    theme(
      plot.background = element_rect(fill = "#FFFFE0", color = NA),
      panel.background = element_rect(fill = "#FFFFE0", color = NA),
      plot.margin = margin(2, 2, 2, 2)
    )

  if (!is.null(title_txt)) {
    p <- p + annotate("text", x = 0.00, y = 1.36, label = title_txt, size = title_size, fontface = "plain", color = "black")
  }
  p
}

# Supp Fig 5: Total
p_sf5 <- draw_venn3(tot_fix, title_txt = NULL, num_size = 7.5, cat_size = 7.0, bottom_size = 6.0)
ggsave(file.path(OUT_DIR, "plots", "Supp_Fig_5_venn_total.png"), p_sf5, width = 6.8, height = 6.8, dpi = 300)
ggsave(file.path(OUT_DIR, "plots", "Supp_Fig_5_venn_total.pdf"), p_sf5, width = 6.8, height = 6.8)

# Supp Fig 6: 3x3 Subgroups
sub_labels <- c("Male", "Female", "<60 years", ">=60 years",
                "BMI < 24 kg/m2", "BMI >= 24 kg/m2", "PRS T1", "PRS T2", "PRS T3")
venn_list <- lapply(sub_labels, function(lbl) {
  rw <- res_fix$venn[res_fix$venn$Group == lbl, ]
  draw_venn3(rw, title_txt = lbl, num_size = 4.6, cat_size = 4.3, bottom_size = 3.8, title_size = 4.1)
})
p_sf6 <- wrap_plots(venn_list, ncol = 3, nrow = 3) &
  theme(plot.background = element_rect(fill = "#FFFFE0", color = NA))
ggsave(file.path(OUT_DIR, "plots", "Supp_Fig_6_venn_subgroups.png"), p_sf6, width = 10.5, height = 10.8, dpi = 300)
ggsave(file.path(OUT_DIR, "plots", "Supp_Fig_6_venn_subgroups.pdf"), p_sf6, width = 10.5, height = 10.8)

# ------------------------------------------------------------------------------
# 4. Supplementary Figure 7: Count & Layer Distributions Across 7 Groups (A-F)
# ------------------------------------------------------------------------------
sf7_groups <- list(
  list(label = "1.Total",          fn = function(d) rep(TRUE, nrow(d))),
  list(label = "2.Male",           fn = function(d) d$sex == "Male"),
  list(label = "3.Female",         fn = function(d) d$sex == "Female"),
  list(label = "4.under 60 years", fn = function(d) d$age_start < 60),
  list(label = "5.over 60 years",  fn = function(d) d$age_start >= 60),
  list(label = "6.BMI < 24 kg/m2", fn = function(d) !is.na(d$BMI) & d$BMI < 24),
  list(label = "7.BMI >= 24 kg/m2",fn = function(d) !is.na(d$BMI) & d$BMI >= 24)
)
sf7_grp_levels <- sapply(sf7_groups, `[[`, "label")

build_sf7_panel_data <- function(df, col_name, panel_id, metric_label) {
  sub_valid <- df[!is.na(df[[col_name]]), , drop = FALSE]
  vals <- sort(unique(sub_valid[[col_name]]))
  rows <- list()
  for (g in sf7_groups) {
    dsub <- sub_valid[g$fn(sub_valid), , drop = FALSE]
    tbl <- table(factor(dsub[[col_name]], levels = vals))
    rows[[g$label]] <- data.frame(
      Panel = panel_id,
      Metric = metric_label,
      Group = g$label,
      Value = as.character(vals),
      N = as.integer(tbl),
      Group_Total = nrow(dsub),
      stringsAsFactors = FALSE
    )
  }
  out <- bind_rows(rows)
  out$Group <- factor(out$Group, levels = sf7_grp_levels)
  out$Value <- factor(out$Value, levels = as.character(vals))
  out
}

sf7_A <- build_sf7_panel_data(cases_fix, "class1",   "A", "count of\nclass 1")
sf7_B <- build_sf7_panel_data(cases_fix, "class1_l", "B", "layer of\nclass 1")
sf7_C <- build_sf7_panel_data(cases_fix, "class2",   "C", "count of\nclass 2")
sf7_D <- build_sf7_panel_data(cases_fix, "class2_l", "D", "layer of\nclass 2")
sf7_E <- build_sf7_panel_data(cases_fix, "class3",   "E", "count of\nclass 3")
sf7_F <- build_sf7_panel_data(cases_fix, "class3_l", "F", "layer of\nclass 3")

# Hard assertions on Supp Fig 7 totals (ensures Class 2 layer == 22,199, NOT 22,504!)
stopifnot(sum(sf7_A$N[sf7_A$Group == "1.Total"]) == 10225L)
stopifnot(sum(sf7_B$N[sf7_B$Group == "1.Total"]) == 10225L)
stopifnot(sum(sf7_C$N[sf7_C$Group == "1.Total"]) == 22199L)
stopifnot(sum(sf7_D$N[sf7_D$Group == "1.Total"]) == 22199L)
stopifnot(sum(sf7_E$N[sf7_E$Group == "1.Total"]) == 23418L)
stopifnot(sum(sf7_F$N[sf7_F$Group == "1.Total"]) == 23418L)
cat("[Step 3] Supp Fig 7 denominator assertions PASSED (C1=10225, C2=22199, C3=23418 for both count & layer)!\n")

pal9 <- c("grey70", "darkred", "orange", "darkgreen", "blue", "purple", "darkcyan", "tan3", "deeppink4")

plot_sf7_panel <- function(df, panel_title, legend_title, subtitle_txt) {
  n_vals <- length(levels(df$Value))
  ymax <- max(df$N) * 1.18
  ggplot(df, aes(x = Group, y = N, fill = Value)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.86), width = 0.82) +
    scale_fill_manual(values = pal9[seq_len(n_vals)], name = legend_title) +
    geom_text(
      aes(label = ifelse(N > 0, as.character(N), "")),
      position = position_dodge(width = 0.86),
      angle = 90, hjust = -0.15, vjust = 0.5, size = 2.3, color = "black"
    ) +
    scale_y_continuous(limits = c(0, ymax), expand = c(0, 0)) +
    labs(x = "Group", y = "N", title = panel_title, subtitle = subtitle_txt) +
    theme_gray(base_size = 9.5) +
    theme(
      plot.title = element_text(face = "bold", size = 11, hjust = 0),
      plot.subtitle = element_text(size = 8.5, color = "grey30", hjust = 0),
      axis.text.x = element_text(size = 7.8, angle = 15, hjust = 1),
      axis.text.y = element_text(size = 8.5),
      legend.key.size = unit(0.40, "cm"),
      legend.title = element_text(size = 8.5),
      legend.text = element_text(size = 8),
      plot.background = element_rect(fill = "white", color = NA)
    )
}

p_sf7 <- (
  plot_sf7_panel(sf7_A, "A", "count of\nclass 1", "Class 1 eligible (n = 10,225)") |
  plot_sf7_panel(sf7_B, "B", "layer of\nclass 1", "Class 1 eligible (n = 10,225)")
) / (
  plot_sf7_panel(sf7_C, "C", "count of\nclass 2", "Class 2 eligible (n = 22,199)") |
  plot_sf7_panel(sf7_D, "D", "layer of\nclass 2", "Class 2 eligible (n = 22,199)")
) / (
  plot_sf7_panel(sf7_E, "E", "count of\nclass 3", "Class 3 eligible (n = 23,418)") |
  plot_sf7_panel(sf7_F, "F", "layer of\nclass 3", "Class 3 eligible (n = 23,418)")
)

ggsave(file.path(OUT_DIR, "plots", "Supp_Fig_7_count_layer.png"), p_sf7, width = 14.5, height = 16.0, dpi = 300)
ggsave(file.path(OUT_DIR, "plots", "Supp_Fig_7_count_layer.pdf"), p_sf7, width = 14.5, height = 16.0)

# ------------------------------------------------------------------------------
# 5. Export Consolidated Excel Workbook (Fixed + Baseline Comparison)
# ------------------------------------------------------------------------------
wb <- createWorkbook()
addWorksheet(wb, "SuppFig4_5_6_Fixed")
writeData(wb, "SuppFig4_5_6_Fixed", res_fix$venn)

addWorksheet(wb, "SuppFig4_5_6_Baseline")
writeData(wb, "SuppFig4_5_6_Baseline", res_base$venn)

comp_venn <- res_fix$venn %>%
  select(Group, Denom_Fixed = Denom_N, C1_Fixed = C1_Total, C1_Pct_Fixed = C1_Pct,
         C2_Fixed = C2_Total, C2_Pct_Fixed = C2_Pct, C3_Fixed = C3_Total, C3_Pct_Fixed = C3_Pct,
         None_Fixed = No_New_Onset) %>%
  left_join(
    res_base$venn %>%
      select(Group, Denom_Base = Denom_N, C1_Base = C1_Total, C1_Pct_Base = C1_Pct,
             C2_Base = C2_Total, C2_Pct_Base = C2_Pct, C3_Base = C3_Total, C3_Pct_Base = C3_Pct,
             None_Base = No_New_Onset),
    by = "Group"
  ) %>%
  mutate(Denom_Diff = Denom_Fixed - Denom_Base,
         C1_Diff = C1_Fixed - C1_Base,
         C2_Diff = C2_Fixed - C2_Base,
         C3_Diff = C3_Fixed - C3_Base,
         None_Diff = None_Fixed - None_Base)

addWorksheet(wb, "SuppFig4_5_6_Comparison")
writeData(wb, "SuppFig4_5_6_Comparison", comp_venn)

sf7_all <- bind_rows(sf7_A, sf7_B, sf7_C, sf7_D, sf7_E, sf7_F)
addWorksheet(wb, "SuppFig7_Fixed_Long")
writeData(wb, "SuppFig7_Fixed_Long", sf7_all)

saveWorkbook(wb, file.path(OUT_DIR, "tables", "supp_fig4_to_7_data.xlsx"), overwrite = TRUE)
cat(">>> STEP 3 PASS: Supp Fig 4-7 plots and tables exported cleanly! <<<\n")