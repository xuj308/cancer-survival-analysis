# TCGA-PRAD Prostate Cancer Survival Analysis

Classical time-to-event survival analysis on the **TCGA-PRAD (Prostate Adenocarcinoma)** cohort using **R**.

## Directory Contents

```text
tcga_prad_survival/
├── prad_cox_km_analysis.R      # Kaplan-Meier & Cox PH analysis script in R
├── prad_cox_results.csv        # Cox proportional hazards model summary table
├── tcga_prad_km_tstage.png     # Kaplan-Meier survival curve stratified by T-stage
└── README.md
```

## Methodology

- **Tech Stack:** R (`tidyverse`, `survival`, `survminer`, `broom`)
- **Analysis:**
  - Exploratory Kaplan-Meier survival estimation (`survfit`, `ggsurvplot`) stratified by clinical tumor stage (T-stage).
  - Cox proportional hazards regression (`coxph`) exported as a tidy summary table (`prad_cox_results.csv`).

## Results

- **Survival Curve:** Kaplan-Meier plot stratified by T-stage (`tcga_prad_km_tstage.png`).
- **Regression Output:** [`prad_cox_results.csv`](prad_cox_results.csv).

![TCGA-PRAD KM Curve by T-Stage](tcga_prad_km_tstage.png)

## How to Run

1. Place the raw TCGA-PRAD clinical dataset in the local path referenced at the top of `prad_cox_km_analysis.R`.
2. Install required R packages if needed:
   ```r
   install.packages(c("tidyverse", "survival", "survminer", "broom"))
   ```
3. Run `prad_cox_km_analysis.R` in RStudio or via `Rscript`.
