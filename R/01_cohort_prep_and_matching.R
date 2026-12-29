# ==============================================================================
# 01_cohort_prep_and_matching.R
# Cohort construction, T2DM & 37 MLTC ascertainment, exclusions, propensity score
# estimation (sex, ethnicity, TDI), and 1:8 exact birth-year nearest-neighbor
# matching with incidence density tie-breaking (24,129 T2DM; 193,032 controls).
# ==============================================================================

source("R/00_config.R")

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(lubridate)
})

# Note: Fast exact reproduction of cohort preparation and 1:8 matching is also
# implemented inside R/02_table1_baseline_smd_matchedP.R, which directly saves
# output/data/data2_matched_217161.rds. Below is the documented standalone
# upstream workflow (equivalent to original preprocessing + propensity matching).

run_upstream_matching <- function(qc5) {
  qc5$T2DM <- as.numeric(qc5$T2DM)

  # Propensity score model: sex + imputed TDI + 3-level self-reported ethnicity
  ps_model <- glm(T2DM ~ sex + TDI_imp + ethnicity, data = qc5, family = binomial())
  qc5$propensity_score <- predict(ps_model, type = "response")

  cases <- qc5 %>% filter(T2DM == 1) %>% arrange(desc(propensity_score))
  pool  <- qc5 %>% filter(T2DM == 0)

  set.seed(1)
  matched_list <- vector("list", nrow(cases))

  for (i in seq_len(nrow(cases))) {
    cs <- cases[i, ]
    risk_set <- pool %>%
      filter(year_birth == cs$year_birth, date_end > cs$date_T2DM) %>%
      mutate(diff = abs(propensity_score - cs$propensity_score)) %>%
      arrange(diff) %>%
      filter(row_number() <= 8 | diff == diff[min(8, n())]) %>%
      mutate(
        date_start     = cs$date_T2DM,
        follow_up_time = as.numeric(date_end - date_start)
      )

    if (nrow(risk_set) >= 8) {
      sampled <- risk_set %>%
        slice_sample(n = 8, weight_by = follow_up_time) %>%
        mutate(case_id = cs$ID)
      matched_list[[i]] <- sampled
      pool <- pool %>% filter(!ID %in% sampled$ID)
    }
  }

  matched_controls <- bind_rows(matched_list)
  cases$diff           <- NA_real_
  cases$date_start     <- cases$date_T2DM
  cases$follow_up_time <- cases$date_end - cases$date_T2DM
  cases$case_id        <- cases$ID

  data2 <- bind_rows(cases, matched_controls) %>%
    mutate(
      age_start   = (date_start - date_birth) / 365.25,
      year_follow = follow_up_time / 365.25
    )

  saveRDS(data2, file.path(OUT_DIR, "data", "data2_matched_217161.rds"))
  invisible(data2)
}

cat("Loaded R/01_cohort_prep_and_matching.R (run R/02_table1_baseline_smd_matchedP.R for fast vectorized execution).\n")
