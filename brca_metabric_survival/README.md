# METABRIC Breast Cancer Survival Analysis

End-to-end survival modeling on the **METABRIC Breast Cancer** cohort (`n = 1,937`), combining classical statistical analysis in **R** (Kaplan-Meier curves and Cox proportional hazards) with a leakage-free **PyTorch DeepSurv** multimodal ablation study.

## Directory Contents

```text
brca_metabric_survival/
├── results/
│   ├── brca_metabric_km_er_hormone.png   # Kaplan-Meier curve stratified by ER / hormone therapy
│   ├── metabric_ablation_comparison.png  # DeepSurv 4-model ablation comparison plot
│   ├── metabric_ablation_metrics.csv     # Summary C-index and stability metrics
│   └── metabric_cox_results.csv          # Cox PH regression results from R
├── metabric_cox_km_analysis.R            # Classical KM & Cox PH pipeline in R
├── metabric_deepsurv.ipynb               # PyTorch DeepSurv training & ablation notebook
└── README.md
```

## Part 1: Classical Survival Analysis (R)

- **Script:** `metabric_cox_km_analysis.R`
- **Packages:** `tidyverse`, `survival`, `survminer`
- **Methods:** Fits Kaplan-Meier survival curves (`survfit`, `ggsurvplot`) stratified by ER status and hormone therapy, alongside Cox proportional hazards regression (`coxph`) for interpretable hazard ratios on clinical variables.
- **Outputs:**
  - `results/brca_metabric_km_er_hormone.png`
  - `results/metabric_cox_results.csv`

![METABRIC KM Curve (ER / Hormone Therapy)](results/brca_metabric_km_er_hormone.png)

## Part 2: DeepSurv Multimodal Ablation Study (PyTorch)

- **Notebook:** `metabric_deepsurv.ipynb`
- **Packages:** `numpy`, `pandas`, `scikit-learn`, `torch`, `matplotlib`
- **Loss Function:** Negative Cox partial likelihood loss.

### Leakage-Free Preprocessing

To avoid data leakage, survival targets (`OS_MONTHS`, `OS_STATUS`) and sample identifiers are separated before preprocessing. Missing-value filtering, median imputation, **Top-500 variance-based gene selection**, and feature scaling are fit strictly on the training split (`n = 1,549`) and then applied to the held-out test set (`n = 388`).

### Key Modeling Result

A 4-model ablation study evaluates clinical features (`3` features) against high-dimensional gene expression features (`500` features):

- **Naive early concatenation** of clinical and gene features tends to overfit on the high-dimensional genomic inputs.
- **Best Architecture (`Model_C_LateFusion_d8`):** Uses a dual-branch late-fusion design with an **8-dimensional gene embedding bottleneck** and differential L2 regularization (`AdamW`), achieving a held-out **Test C-index of `0.6508`** with improved stability.

See full quantitative comparisons in [`results/metabric_ablation_metrics.csv`](results/metabric_ablation_metrics.csv).

![METABRIC DeepSurv Ablation Comparison](results/metabric_ablation_comparison.png)

## How to Run

1. Place the raw METABRIC clinical and gene expression files in the local data path referenced at the top of `metabric_cox_km_analysis.R` and `metabric_deepsurv.ipynb`.
2. Run `metabric_cox_km_analysis.R` in RStudio or via `Rscript`.
3. Run `metabric_deepsurv.ipynb` in Jupyter Notebook.
