# ==============================================================================
# 03_mltc_cox_screening.R
# Multivariable Cox proportional hazards screening of 37 candidate MLTCs
# comparing individuals with T2DM (n = 24,129) vs. 1:8 matched controls
# (n = 193,032), selecting conditions with IR >= 0.5/1,000 person-years,
# HR > 1, and Benjamini-Hochberg P_FDR < 0.05 (20 T2DM-associated MLTCs).
# ==============================================================================

source("R/00_config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(survival)
  library(openxlsx)
  library(forestploter)
})

data2 <- readRDS(file.path(OUT_DIR, "data", "data2_matched_217161.rds"))

mltc_37 <- c(
  "hypertension", "CHD", "AF", "HF", "PVD", "stroke", "TIA",
  "epilepsy", "dementia", "PKD", "migraine", "multiple_sclerosis",
  "depression", "anxiety", "bipolar", "schizophrenia",
  "learning_disability", "eating_disorders",
  "asthma", "COPD", "bronchiectasis",
  "dyspepsia", "IBS", "FID", "diverticulum", "IBD", "viral_hepatitis", "CLD",
  "CKD", "thyroid_disorders", "rheumatoid_arthritis", "dermatitis",
  "glaucoma", "low_vision", "hearing_loss", "sinusitis", "cancer"
)

screen_mltc_cox <- function(data, disease) {
  date_col <- paste0("date_", disease)
  sub <- data %>%
    filter(is.na(.data[[date_col]]) | .data[[date_col]] > date_start) %>%
    mutate(
      event = as.integer(.data[[disease]]),
      time_follow = ifelse(event == 1L,
                           as.numeric(.data[[date_col]] - date_start),
                           as.numeric(date_end - date_start))
    )

  fit <- coxph(Surv(time_follow, event) ~ T2DM + sex + ethnicity + age_start + smoking + alcohol + TDI_imp,
               data = sub)
  s <- summary(fit)

  rates <- sub %>%
    group_by(T2DM) %>%
    summarize(
      n_events = sum(event, na.rm = TRUE),
      py = sum(time_follow, na.rm = TRUE) / 365.25,
      ir_1000 = (n_events / py) * 1000,
      .groups = "drop"
    )

  r1 <- rates %>% filter(T2DM == 1)
  r0 <- rates %>% filter(T2DM == 0)

  hr    <- s$coefficients["T2DM", "exp(coef)"]
  ci    <- s$conf.int["T2DM", 3:4]
  z_val <- s$coefficients["T2DM", "z"]
  p_val <- s$coefficients["T2DM", "Pr(>|z|)"]

  data.frame(
    disease = disease,
    T2DM_events_IR     = sprintf("%d (%.1f)", r1$n_events, r1$ir_1000),
    Control_events_IR  = sprintf("%d (%.1f)", r0$n_events, r0$ir_1000),
    T2DM_IR_per_1000PY = r1$ir_1000,
    hr    = hr,
    lower = ci[1],
    upper = ci[2],
    HR_95CI = sprintf("%.3f (%.3f - %.3f)", hr, ci[1], ci[2]),
    Z = z_val,
    P = p_val,
    stringsAsFactors = FALSE
  )
}

res_cox_37 <- bind_rows(lapply(mltc_37, function(d) screen_mltc_cox(data2, d))) %>%
  mutate(P_FDR = p.adjust(P, method = "BH")) %>%
  arrange(desc(hr))

cand_20 <- res_cox_37 %>% filter(T2DM_IR_per_1000PY >= 0.5, hr > 1, P_FDR < 0.05)

write.xlsx(res_cox_37, file.path(OUT_DIR, "tables", "Supp_Fig2_cox_37_mltcs.xlsx"), overwrite = TRUE)
saveRDS(cand_20$disease, file.path(OUT_DIR, "data", "candidate_20_mltcs.rds"))
cat(sprintf("Screened 37 MLTCs -> %d T2DM-associated conditions retained.\n", nrow(cand_20)))
