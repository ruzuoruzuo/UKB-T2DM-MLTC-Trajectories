# ==============================================================================
# 04_disease_pairs_and_temporal_order.R
# Step 4A: Co-occurrence screening across all 190 unordered pairs formed by the
#          20 T2DM-associated MLTCs (co-occurrence >= 0.25%, RR > 1, Phi > 0,
#          BH P_FDR < 0.05 -> 73 candidate pairs).
# Step 4B: Predominant temporal order test (D1 -> D2 vs. D2 -> D1) and 1:2
#          nested case-control conditional logistic regression adjusted for sex,
#          age at end of follow-up, smoking, alcohol, and TDI -> 26 core directed
#          pairs (Supplementary Table 2; Figure 1 network edges).
# ==============================================================================

source("R/00_config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(survival)
  library(openxlsx)
})

data2 <- readRDS(file.path(OUT_DIR, "data", "data2_matched_217161.rds"))
cases <- data2 %>% filter(T2DM == 1)

cand_20 <- c(
  "hypertension", "CKD", "CHD", "HF", "PVD", "AF", "stroke", "dementia",
  "COPD", "FID", "TIA", "low_vision", "depression", "diverticulum",
  "glaucoma", "hearing_loss", "dermatitis", "epilepsy", "PKD", "asthma"
)

# --- Step 4A: Co-occurrence, RR, and Phi-correlation across 190 pairs ---------
pair_mat <- combn(cand_20, 2)
res_190 <- vector("list", ncol(pair_mat))

for (k in seq_len(ncol(pair_mat))) {
  d1 <- pair_mat[1, k]; d2 <- pair_mat[2, k]
  c1 <- paste0("date_", d1); c2 <- paste0("date_", d2)
  sub <- cases %>%
    filter((is.na(.data[[c1]]) | .data[[c1]] >= date_T2DM) &
           (is.na(.data[[c2]]) | .data[[c2]] >= date_T2DM))

  Nij <- as.numeric(nrow(sub))
  Ci  <- as.numeric(sum(!is.na(sub[[c1]])))
  Cj  <- as.numeric(sum(!is.na(sub[[c2]])))
  Cij <- as.numeric(sum(!is.na(sub[[c1]]) & !is.na(sub[[c2]])))

  co_rate <- (Cij / Nij) * 100
  RR  <- (Cij * Nij) / (Ci * Cj)
  Phi <- (Cij * Nij - Ci * Cj) / sqrt(Ci * Cj * (Nij - Ci) * (Nij - Cj))

  z_RR  <- log(RR) / sqrt((1 / Cij) - (1 / Nij) + (1 / (Ci * Cj / Nij)) - (1 / Nij))
  p_RR  <- 2 * pnorm(abs(z_RR), lower.tail = FALSE)
  z_Phi <- Phi * sqrt(max(Cij, Cj) - 2) / sqrt(1 - Phi^2)
  p_Phi <- 2 * pnorm(abs(z_Phi), lower.tail = FALSE)

  res_190[[k]] <- data.frame(
    D1 = d1, D2 = d2,
    Comorbidity_Rate = co_rate,
    RR_Estimate = RR, RR_p_value = p_RR,
    Phi_Estimate = Phi, Phi_p_value = p_Phi,
    stringsAsFactors = FALSE
  )
}

result_pairs_190 <- bind_rows(res_190) %>%
  mutate(
    RR_p_FDR  = p.adjust(RR_p_value,  method = "BH"),
    Phi_p_FDR = p.adjust(Phi_p_value, method = "BH")
  )

result_pairs_73 <- result_pairs_190 %>%
  filter(Comorbidity_Rate >= 0.25, RR_Estimate > 1, RR_p_FDR < 0.05,
         Phi_Estimate > 0, Phi_p_FDR < 0.05)

write.xlsx(result_pairs_190, file.path(OUT_DIR, "tables", "result_pairs_190.xlsx"), overwrite = TRUE)
write.xlsx(result_pairs_73,  file.path(OUT_DIR, "tables", "result_pairs_73.xlsx"),  overwrite = TRUE)

# --- Step 4B: Temporal order & 1:2 nested case-control conditional logistic ---
run_temporal_pair <- function(data_case, d1_in, d2_in) {
  set.seed(1)
  c1 <- paste0("date_", d1_in); c2 <- paste0("date_", d2_in)
  sub <- data_case %>%
    filter((is.na(.data[[c1]]) | .data[[c1]] >= date_T2DM) &
           (is.na(.data[[c2]]) | .data[[c2]] >= date_T2DM))

  sub$direction <- ifelse(
    sub[[c1]] < sub[[c2]], paste(d1_in, d2_in, sep = "->"),
    ifelse(sub[[c1]] > sub[[c2]], paste(d2_in, d1_in, sep = "->"), NA_character_)
  )
  ft <- table(sub$direction, useNA = "no")
  x <- as.numeric(max(ft)); n <- as.numeric(sum(ft))
  p_temp <- prop.test(x = x, n = n, p = 0.5, alternative = "greater")$p.value

  dom <- names(which.max(ft))
  sp  <- strsplit(dom, "->")[[1]]
  D1 <- sp[1]; D2 <- sp[2]
  c_D2 <- paste0("date_", D2)

  sub <- sub %>%
    filter(is.na(direction) | direction == dom) %>%
    mutate(age_end = as.integer((date_end - date_birth) / 365.25))

  cases_D2 <- sub %>%
    filter(!is.na(.data[[c_D2]])) %>%
    mutate(age_end = as.integer((.data[[c_D2]] - date_birth) / 365.25))

  pool <- sub
  ctrl_list <- vector("list", nrow(cases_D2))
  for (i in seq_len(nrow(cases_D2))) {
    cs <- cases_D2[i, ]
    rs <- pool %>% filter(sex == cs$sex, age_end == cs$age_end, is.na(.data[[c_D2]]))
    if (nrow(rs) >= 2) {
      smp <- rs %>% slice_sample(n = 2, weight_by = year_follow) %>% mutate(case_D2_id = cs$ID)
      ctrl_list[[i]] <- smp
      pool <- pool %>% filter(!ID %in% smp$ID)
    }
  }
  matched_ctrl <- bind_rows(ctrl_list)
  cases_D2$case_D2_id <- cases_D2$ID
  data_D2 <- bind_rows(cases_D2, matched_ctrl)

  fit <- clogit(get(D2) ~ get(D1) + sex + age_end + smoking + alcohol + TDI_imp + strata(case_D2_id),
                data = data_D2)
  or_est <- exp(coef(fit)[1])
  ci     <- exp(confint(fit)[1, ])
  p_val  <- summary(fit)$coefficients[1, 5]

  data.frame(
    D1 = D1, D2 = D2,
    propD1D2   = x / n,
    P_temporal = p_temp,
    match_rate = nrow(matched_ctrl) / (2 * nrow(cases_D2)),
    OR         = or_est,
    OR95CI     = sprintf("%.3f (%.3f - %.3f)", or_est, ci[1], ci[2]),
    P_OR       = p_val,
    stringsAsFactors = FALSE
  )
}

res_temp_73 <- bind_rows(lapply(seq_len(nrow(result_pairs_73)), function(j) {
  run_temporal_pair(cases, result_pairs_73$D1[j], result_pairs_73$D2[j])
})) %>%
  mutate(
    P_temporal_FDR = p.adjust(P_temporal, method = "BH"),
    P_OR_FDR       = p.adjust(P_OR,       method = "BH"),
    Selected_26    = (OR > 1 & P_temporal_FDR < 0.05 & P_OR_FDR < 0.05)
  )

write.xlsx(res_temp_73, file.path(OUT_DIR, "tables", "Supp_Table_2_temporal_pairs_73.xlsx"), overwrite = TRUE)
cat(sprintf("Temporal pair screening: %d candidate pairs -> %d core directed pairs selected.\n",
            nrow(res_temp_73), sum(res_temp_73$Selected_26)))
