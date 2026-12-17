library(tidyverse)
library(survminer)
library(survival)
library(broom)

# 1. Load METABRIC breast cancer clinical data (skip 4 metadata header rows)
clin_raw <- read_tsv("brca_metabric/data_clinical_patient.txt", skip = 4)

# 2. Clean clinical variables and engineer survival analysis covariates
clin_clean <- clin_raw |> 
  select(
    PATIENT_ID,
    AGE_AT_DIAGNOSIS,
    ER_IHC,
    OS_MONTHS,
    OS_STATUS,
    HORMONE_THERAPY,
    SEX
  ) |> 
  # Filter out missing or non-positive overall survival records and missing treatment/IHC labels
  filter(
    !is.na(OS_MONTHS),
    OS_MONTHS > 0,
    !is.na(OS_STATUS),
    !is.na(ER_IHC),
    !is.na(HORMONE_THERAPY)
  ) |> 
  mutate(
    # Encode overall survival outcome: 1 = deceased ("1:DECEASED"), 0 = living/censored
    os_event = if_else(str_starts(OS_STATUS, "1"), 1, 0),
    AGE = as.numeric(AGE_AT_DIAGNOSIS),
    # Standardize ER immunohistochemistry status (+ vs -); matches both "Positive" and cBioPortal's "Positve"
    ER_IHC_group = case_when(
      str_detect(ER_IHC, "Posit") ~ "+",
      str_detect(ER_IHC, "Negative") ~ "-",
      .default = NA_character_
    ),
    # Standardize adjuvant hormone therapy indicator (Y vs N)
    HORMONE_THERAPY_group = case_when(
      str_detect(HORMONE_THERAPY, "YES") ~ "Y",
      str_detect(HORMONE_THERAPY, "NO") ~ "N",
      .default = NA_character_
    )
  ) |>  
  filter(!is.na(ER_IHC_group), !is.na(HORMONE_THERAPY_group))

# Quick cross-tabulation check of ER status vs. survival events
table(clin_clean$ER_IHC_group, clin_clean$os_event)

# 3. Fit Kaplan-Meier survival curves stratified by ER status and hormone therapy
km_brca <- survfit(Surv(OS_MONTHS, os_event) ~ ER_IHC_group + HORMONE_THERAPY_group, data = clin_clean)

km_plot <- ggsurvplot(
  km_brca,
  data = clin_clean,
  pval = TRUE,
  risk.table = TRUE,
  title = "METABRIC Breast Cancer Overall Survival by ER Status and Hormone Therapy",
  xlab = "Time (Months)",
  ylab = "Overall Survival Probability",
  legend.title = "ER & Hormone Therapy",
  ggtheme = theme_minimal()
)
print(km_plot)

# Save publication-ready KM plot via native png device
png("metabric_km_er_hormone.png", width = 9, height = 6.5, units = "in", res = 300)
print(km_plot)
dev.off()

# 4. Fit multivariable Cox proportional hazards model
cox_model <- coxph(Surv(OS_MONTHS, os_event) ~ HORMONE_THERAPY_group + ER_IHC_group + AGE, data = clin_clean)
cox_results <- tidy(cox_model, exponentiate = TRUE, conf.int = TRUE)
print(cox_results)

# 5. Verify proportional hazards assumption (Schoenfeld residuals test)
ph_test <- cox.zph(cox_model)
print(ph_test)

# 6. Export cleaned clinical dataset and Cox regression summary for downstream modeling
write_csv(clin_clean, "brca_metabric_clinical_clean.csv")
write_csv(cox_results, "metabric_cox_results.csv")