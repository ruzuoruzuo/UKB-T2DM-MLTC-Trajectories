# ==============================================================================
# 06c_overlap_table_and_examples.R
# Supplementary Table 10: Mutually exclusive 8-combination patient overlap
# (n = 9,453) and 4 illustrative individual-level mappings in Class 1.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(openxlsx)
})

if (!exists("OUT_DIR")) source("R/00_config.R")
cases <- readRDS(file.path(OUT_DIR, "data", "cases_fixed.rds"))
N_ALL <- nrow(cases)
stopifnot(N_ALL == 24129L)

a <- subset(cases, !is.na(class1) & !is.na(class2) & !is.na(class3))
N_JOINT <- nrow(a)
stopifnot(N_JOINT == 9453L)

c1 <- a$class1_2 == 1
c2 <- a$class2_2 == 1
c3 <- a$class3_2 == 1

combos <- data.frame(
  Combination = c(
    "No newly recorded condition in any trajectory class",
    "Class 1 only (Cardiac–respiratory–urinary)",
    "Class 2 only (Neuro–digestive)",
    "Class 3 only (Cerebrovascular)",
    "Class 1 + Class 2",
    "Class 1 + Class 3",
    "Class 2 + Class 3",
    "All three classes (Class 1 + Class 2 + Class 3)",
    "Total joint-eligible sample"
  ),
  n = c(
    sum(!c1 & !c2 & !c3),
    sum( c1 & !c2 & !c3),
    sum(!c1 &  c2 & !c3),
    sum(!c1 & !c2 &  c3),
    sum( c1 &  c2 & !c3),
    sum( c1 & !c2 &  c3),
    sum(!c1 &  c2 &  c3),
    sum( c1 &  c2 &  c3),
    N_JOINT
  ),
  stringsAsFactors = FALSE
)
stopifnot(sum(combos$n[1:8]) == N_JOINT)
combos$`% of joint-eligible cohort (n = 9,453)` <- sprintf("%.2f%%", combos$n / N_JOINT * 100)
combos$`% of full T2DM cohort (n = 24,129)`     <- sprintf("%.2f%%", combos$n / N_ALL * 100)

# Class-specific marginal presence & eligibility funnel
n_c1_el <- sum(!is.na(cases$class1)); n_c1_pos <- sum(cases$class1_2 == 1, na.rm = TRUE)
n_c2_el <- sum(!is.na(cases$class2)); n_c2_pos <- sum(cases$class2_2 == 1, na.rm = TRUE)
n_c3_el <- sum(!is.na(cases$class3)); n_c3_pos <- sum(cases$class3_2 == 1, na.rm = TRUE)

funnel <- data.frame(
  Analytic_Sample = c(
    "Full T2DM cohort",
    "Class 1-eligible (free of all 8 Class 1 MLTCs prior to T2DM)",
    "Class 2-eligible (free of all 4 Class 2 MLTCs prior to T2DM)",
    "Class 3-eligible (free of both Class 3 MLTCs prior to T2DM)",
    "Joint-eligible cohort (free of all 14 trajectory MLTCs prior to T2DM)"
  ),
  Eligible_N = c(N_ALL, n_c1_el, n_c2_el, n_c3_el, N_JOINT),
  Excluded_Prior_MLTC_n = c(0L, N_ALL - n_c1_el, N_ALL - n_c2_el, N_ALL - n_c3_el, N_ALL - N_JOINT),
  Pct_of_Full_T2DM = sprintf("%.2f%%", c(N_ALL, n_c1_el, n_c2_el, n_c3_el, N_JOINT) / N_ALL * 100),
  With_New_Onset_in_Class = c(
    "—",
    sprintf("%d (%.2f%% of %d)", n_c1_pos, n_c1_pos / n_c1_el * 100, n_c1_el),
    sprintf("%d (%.2f%% of %d)", n_c2_pos, n_c2_pos / n_c2_el * 100, n_c2_el),
    sprintf("%d (%.2f%% of %d)", n_c3_pos, n_c3_pos / n_c3_el * 100, n_c3_el),
    sprintf("C1: %d (%.2f%%); C2: %d (%.2f%%); C3: %d (%.2f%%)",
            sum(c1), mean(c1)*100, sum(c2), mean(c2)*100, sum(c3), mean(c3)*100)
  ),
  stringsAsFactors = FALSE
)

# Part B: 4 Illustrative Individual Patient Examples (verified against real Class 1 eligible cohort n=10,225)
c1_el <- subset(cases, !is.na(class1))
ex1_n <- sum(c1_el$class1 == 0)
ex2_n <- sum(c1_el$class1 == 1 & c1_el$hypertension == 1)
ex3_n <- sum(c1_el$class1 == 2 & c1_el$hypertension == 1 & c1_el$CKD == 1)
ex4_n <- sum(c1_el$class1 == 1 & c1_el$CKD == 1)

part_b <- data.frame(
  Example_Patient = c("Patient 1", "Patient 2", "Patient 3", "Patient 4"),
  Newly_Recorded_Class1_Conditions = c(
    "None of the 8 Class 1 conditions",
    "Hypertension only",
    "Hypertension followed by CKD",
    "CKD only (no prior hypertension, CHD, asthma, COPD, AF, or PVD)"
  ),
  Class1_Presence = c("0 (No)", "1 (Yes)", "1 (Yes)", "1 (Yes)"),
  Class1_Count = c(0L, 1L, 2L, 1L),
  Class1_Network_Layer = c(
    "0 (No condition)",
    "1 (Hypertension)",
    "4 (Highest layer reached = CKD)",
    "4 (Highest layer reached = CKD)"
  ),
  Observed_n_in_Class1_Eligible = c(ex1_n, ex2_n, ex3_n, ex4_n),
  Interpretation = c(
    "Reference group (count = 0, layer = 0) in Class 1 mortality and PRS analyses.",
    "Single early-layer condition; count = 1, highest network layer = 1.",
    "Two distinct Class 1 conditions reaching Layer 4; demonstrates multi-condition accumulation.",
    "Demonstrates that network layer reflects the furthest downstream node reached in Figure 1 (Layer 4 = CKD), NOT the total number of conditions; an individual need not traverse every intermediate node."
  ),
  stringsAsFactors = FALSE
)

cat("[1.6] Part A (8 Mutually Exclusive Combinations, N = 9,453):\n")
print(combos, row.names = FALSE)
cat("\n[1.6] Part B (4 Illustrative Patients, real counts in Class 1 eligible n = 10,225):\n")
print(part_b[, c("Example_Patient", "Newly_Recorded_Class1_Conditions", "Class1_Count", "Class1_Network_Layer", "Observed_n_in_Class1_Eligible")], row.names = FALSE)

wb <- createWorkbook()
addWorksheet(wb, "PartA_8_Combinations")
writeData(wb, "PartA_8_Combinations", combos)
addWorksheet(wb, "PartA_Eligibility_Funnel")
writeData(wb, "PartA_Eligibility_Funnel", funnel)
addWorksheet(wb, "PartB_4_Patient_Examples")
writeData(wb, "PartB_4_Patient_Examples", part_b)
addWorksheet(wb, "Footnotes")
writeData(wb, "Footnotes", data.frame(Footnote = c(
  "Part A summarizes mutually exclusive patient-level overlap across the three trajectory classes among participants free of all 14 trajectory conditions prior to T2DM diagnosis (joint-eligible cohort, n = 9,453; corresponding to Supplementary Figures 4–6), alongside percentages of the full T2DM cohort (n = 24,129).",
  "Note that individual class-specific regression analyses (mortality in Figure 2 and PRS in Figure 3A) use each class's own eligible denominator (Class 1 n = 10,225; Class 2 n = 22,199; Class 3 n = 23,418) to maximize statistical power.",
  "Part B illustrates how individual patient records map onto the three trajectory dimensions (presence, count, and highest network layer) in Class 1 (Layer 1: hypertension; Layer 2: asthma, CHD; Layer 3: COPD, AF, PVD; Layer 4: CKD; Layer 5: HF)."
), stringsAsFactors = FALSE))
saveWorkbook(wb, file.path(OUT_DIR, "tables", "Supp_Table_S10_overlap_and_examples.xlsx"), overwrite = TRUE)

cat(">>> TASK 1.6 PASS: Supp Table S10 (8 Combinations + Funnel + 4 Examples) exported cleanly! <<<\n")