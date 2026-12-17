library(tidyverse)
library(survival)
library(survminer)
library(broom)

# Load TCGA PRAD clinical data (skip 4 metadata header rows)
clin_raw <- read_tsv("prad_tcga_pan_can_atlas_2018/data_clinical_patient.txt", skip = 4)

clin_clean <- clin_raw |>
  # Select core clinical and disease-free survival (DFS) variables
  select(
    PATIENT_ID,
    AGE,
    PATH_T_STAGE,
    DFS_MONTHS,
    DFS_STATUS
  ) |>
  # Exclude invalid or missing survival records
  filter(
    !is.na(DFS_MONTHS),
    DFS_MONTHS > 0,
    !is.na(DFS_STATUS),
    DFS_STATUS != "[Not Available]"
  ) |>
  mutate(
    # Encode DFS outcome: 1 = recurrence/progression, 0 = censored
    dfs_event = if_else(str_starts(DFS_STATUS, "1"), 1, 0),
    AGE = as.numeric(AGE),
    # Group pathological T-stage into broader clinical categories
    stage_group = case_when(
      str_detect(PATH_T_STAGE, "T2") ~ "Early (T2)",
      str_detect(PATH_T_STAGE, "T3|T4") ~ "Locally Advanced (T3/T4)",
      .default = NA_character_
    )
  ) |>
  filter(!is.na(stage_group))

# Fit Kaplan-Meier survival curves by pathological T-stage
km_fit <- survfit(Surv(DFS_MONTHS, dfs_event) ~ stage_group, data = clin_clean)

km_plot <- ggsurvplot(
  km_fit,
  data = clin_clean,
  pval = TRUE,
  conf.int = TRUE,
  risk.table = TRUE,
  palette = c("#2E9FDF", "#E7B800"),
  title = "Disease-Free Survival by Pathological T Stage (TCGA-PRAD)",
  xlab = "Time (Months)",
  ylab = "Disease-Free Survival Probability",
  legend.title = "Pathological Stage",
  legend.labs = c("Early (T2)", "Locally Advanced (T3/T4)"),
  ggtheme = theme_minimal()
)
print(km_plot)

# Save publication-ready KM plot (including risk table) via native png device
png("tcga_prad_km_tstage.png", width = 8, height = 6, units = "in", res = 300)
print(km_plot)
dev.off()

# Fit multivariable Cox proportional hazards model
cox_model <- coxph(Surv(DFS_MONTHS, dfs_event) ~ stage_group + AGE, data = clin_clean)
cox_results <- tidy(cox_model, exponentiate = TRUE, conf.int = TRUE)
print(cox_results)

# Verify proportional hazards assumption (Schoenfeld residuals test)
ph_test <- cox.zph(cox_model)
print(ph_test)

# Export cleaned dataset and Cox model summary
write_csv(clin_clean, "prad_clinical_clean.csv")
write_csv(cox_results, "prad_cox_results.csv")