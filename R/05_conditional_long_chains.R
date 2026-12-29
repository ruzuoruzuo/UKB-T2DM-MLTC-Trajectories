# ==============================================================================
# 05_conditional_long_chains.R
# Within-cohort conditional extension of the 26 core directed pairs into 19
# three- or four-disease chains (D0 -> D1 -> D2), testing conditional D1 -> D2
# associations among T2DM patients with a preceding post-T2DM D0 record
# (Supplementary Table 3; 10 significant hypertension-initiated chains).
# ==============================================================================

source("R/00_config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(survival)
  library(openxlsx)
})

data2 <- readRDS(file.path(OUT_DIR, "data", "data2_matched_217161.rds"))
cases <- data2 %>% filter(T2DM == 1)

run_conditional_chain <- function(sub_cases, d0_label, date_d0_col, d1_in, d2_in) {
  set.seed(1)
  c1 <- paste0("date_", d1_in); c2 <- paste0("date_", d2_in)
  sub <- sub_cases %>%
    filter((is.na(.data[[c1]]) | .data[[c1]] >= .data[[date_d0_col]]) &
           (is.na(.data[[c2]]) | .data[[c2]] >= .data[[date_d0_col]]))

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
    D0 = d0_label, D1 = D1, D2 = D2,
    propD1D2 = x / n, P_temporal = p_temp,
    OR = or_est, OR95CI = sprintf("%.3f (%.3f - %.3f)", or_est, ci[1], ci[2]),
    P_OR = p_val, stringsAsFactors = FALSE
  )
}

c_htn     <- cases %>% filter(!is.na(date_hypertension) & date_hypertension >= date_T2DM)
c_htn_ast <- c_htn %>% filter(!is.na(date_asthma) & date_asthma >= date_hypertension)
c_htn_chd <- c_htn %>% filter(!is.na(date_CHD)    & date_CHD    >= date_hypertension)
c_htn_af  <- c_htn %>% filter(!is.na(date_AF)     & date_AF     >= date_hypertension)
c_dep     <- cases %>% filter(!is.na(date_depression) & date_depression >= date_T2DM)

specs <- list(
  list(c_htn,     "hypertension",        "date_hypertension", "asthma", "COPD"),
  list(c_htn,     "hypertension",        "date_hypertension", "CHD",    "COPD"),
  list(c_htn,     "hypertension",        "date_hypertension", "CHD",    "PVD"),
  list(c_htn,     "hypertension",        "date_hypertension", "CHD",    "AF"),
  list(c_htn,     "hypertension",        "date_hypertension", "COPD",   "AF"),
  list(c_htn_ast, "hypertension-asthma", "date_asthma",       "COPD",   "AF"),
  list(c_htn,     "hypertension",        "date_hypertension", "CHD",    "CKD"),
  list(c_htn,     "hypertension",        "date_hypertension", "AF",     "CKD"),
  list(c_htn,     "hypertension",        "date_hypertension", "CKD",    "HF"),
  list(c_htn,     "hypertension",        "date_hypertension", "COPD",   "HF"),
  list(c_htn,     "hypertension",        "date_hypertension", "AF",     "HF"),
  list(c_htn,     "hypertension",        "date_hypertension", "CHD",    "HF"),
  list(c_htn,     "hypertension",        "date_hypertension", "PVD",    "HF"),
  list(c_htn,     "hypertension",        "date_hypertension", "COPD",   "FID"),
  list(c_htn_ast, "hypertension-asthma", "date_asthma",       "COPD",   "FID"),
  list(c_htn,     "hypertension",        "date_hypertension", "CKD",    "FID"),
  list(c_htn_chd, "hypertension-CHD",    "date_CHD",          "CKD",    "FID"),
  list(c_htn_af,  "hypertension-AF",     "date_AF",           "CKD",    "FID"),
  list(c_dep,     "depression",          "date_depression",   "FID",    "dementia")
)

res_19 <- bind_rows(lapply(specs, function(s) run_conditional_chain(s[[1]], s[[2]], s[[3]], s[[4]], s[[5]]))) %>%
  mutate(
    P_temporal_FDR = p.adjust(P_temporal, method = "BH"),
    P_OR_FDR       = p.adjust(P_OR,       method = "BH")
  )

write.xlsx(res_19, file.path(OUT_DIR, "tables", "Supp_Table_3_long_chains_19.xlsx"), overwrite = TRUE)
cat(sprintf("Conditional long chains: %d tested -> %d significant (P_OR_FDR < 0.05).\n",
            nrow(res_19), sum(res_19$P_OR_FDR < 0.05)))
