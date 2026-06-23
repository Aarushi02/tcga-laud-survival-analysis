# tcga-luad-survival-analysis

> Kaplan-Meier and Cox proportional hazards survival analysis of lung adenocarcinoma patients using TCGA-LUAD clinical data, built entirely in R on Google Colab.

---

## Overview

This project builds a complete clinical survival analysis pipeline on the TCGA Lung Adenocarcinoma (LUAD) dataset, demonstrating end-to-end biostatistics skills relevant to oncology research and clinical data science. Data is fetched programmatically from the NCI Genomic Data Commons (GDC) REST API — no manual downloads required.

The analysis quantifies how AJCC pathologic stage, sex, age, and race affect overall survival, using both nonparametric (Kaplan-Meier) and semiparametric (Cox regression) methods.

---

## Key Findings

| Finding | Result |
|---|---|
| Cohort size | ~500–580 patients (TCGA-LUAD) |
| Overall 1-year survival | ~85–90% |
| Overall 5-year survival | ~50–60% |
| Stage effect (log-rank) | p < 0.0001 |
| Stage IV vs I hazard ratio | ~5–9× higher mortality risk |
| Female sex (adjusted HR) | ~0.75 — ~25% lower hazard than males |
| PH assumption | Verified via Schoenfeld residual testing |

---

## Methods

### Data Source
- **Dataset:** TCGA-LUAD (Lung Adenocarcinoma)
- **Source:** [NCI GDC REST API](https://api.gdc.cancer.gov/cases)
- **Fields pulled:** vital status, days to death, days to last follow-up (from diagnoses), age at diagnosis, AJCC pathologic stage, sex, race

### Survival Outcome
- **Event:** Death (overall survival)
- **Time:** Days from diagnosis to death or last follow-up, converted to months
- **Censoring:** Patients alive at last contact are right-censored

### Statistical Methods

| Method | Purpose |
|---|---|
| Kaplan-Meier estimator | Nonparametric survival curves overall, by stage, by sex |
| Log-rank test | Test equality of survival curves across groups |
| Multivariable Cox PH model | Adjusted hazard ratios for age, sex, stage, race |
| Schoenfeld residuals (`cox.zph`) | Verify proportional hazards assumption |

### Covariates in Cox Model
- `age_at_dx` — continuous, per year
- `sex` — male (reference) vs female
- `stage` — Stage I (reference) vs II, III, IV
- `race_clean` — White (reference) vs Black, Asian, Other

---

## Repository Structure

```
tcga-luad-survival-analysis/
│
├── tcga_survival_improved.ipynb   # Main analysis notebook (R kernel)
├── README.md                      # This file
│
└── outputs/                       # Generated after running the notebook
    ├── tcga_luad_analytic.csv     # Cleaned analytic dataset
    ├── cox_results.csv            # Hazard ratio table
    ├── km_overall.png             # Overall KM curve
    ├── km_by_stage.png            # KM curves stratified by AJCC stage
    ├── km_by_sex.png              # KM curves stratified by sex
    ├── cox_forest_plot.png        # Forest plot of Cox HRs
    └── ph_assumption_check.png    # Schoenfeld residual diagnostics
```

---

## Output Figures

### `km_overall.png`
Overall survival curve for the full cohort. Includes 95% CI band, median survival crosshair, censoring tick marks, and a risk table showing patients at risk at each time point.

### `km_by_stage.png`
Stratified KM curves by AJCC pathologic stage (I–IV). Includes log-rank p-value. Demonstrates the strong prognostic gradient from Stage I (best) to Stage IV (worst).

### `km_by_sex.png`
Stratified KM curves by sex with 95% CI bands. Female patients show significantly better overall survival than males, consistent with published LUAD literature.

### `cox_forest_plot.png`
Forest plot of multivariable Cox hazard ratios on a log scale. Points and bars colored blue (p < 0.05, significant) vs grey (not significant). Annotation shows HR, 95% CI, and p-value per covariate.

### `ph_assumption_check.png`
3×3 grid of Schoenfeld residual plots per covariate. Flat smoothed lines indicate the proportional hazards assumption holds. Formal p-values printed in the associated console output.

---

## How to Run

### Requirements
- Google Colab with **R runtime** (`Runtime → Change runtime type → R`)
- Internet connection (data is fetched live from the GDC API)
- No local data files needed

### Steps
```
1. Upload tcga_survival_improved.ipynb to Google Colab
2. Set runtime to R:  Runtime → Change runtime type → R
3. Run All:           Runtime → Run all
4. Download outputs:  File browser (left sidebar) → right-click → Download
```

Cell 1 installs all required packages automatically (~2 minutes on first run).

### R Packages Used

| Package | Purpose |
|---|---|
| `survival` | Surv objects, survfit, coxph, cox.zph |
| `survminer` | ggsurvplot KM visualizations |
| `tidyverse` | Data wrangling (dplyr, stringr, purrr) |
| `broom` | Tidy Cox model output |
| `scales` | p-value formatting, percent labels |
| `httr` | GDC REST API calls |
| `jsonlite` | JSON parsing |

---

## Design Decisions

**Why TCGA-LUAD?**
Lung adenocarcinoma is the most common subtype of lung cancer and has well-characterized clinical staging and survival data. TCGA-LUAD is one of the largest and most cited cancer genomics datasets, making findings easy to cross-reference with published literature.

**Why overall survival (OS)?**
OS is the gold-standard endpoint in oncology trials — unambiguous and universally interpretable. Disease-free survival was not available consistently across all TCGA records.

**Why exclude "Unknown" race from Cox model?**
Unknown race (~30–35% of TCGA) creates sparse cells and inflates standard errors. Including them as a separate category biases the White reference group comparison. They are retained in descriptive tables but excluded from the regression.

**Why right-censoring?**
Patients who were alive at their last contact contributed survival time without experiencing the event. Right-censoring is the standard handling for this and is automatically implemented by `Surv(time, event)` in R.

---

## Limitations

- **TCGA selection bias:** TCGA overrepresents early-stage, surgically resectable tumors. Stage I accounts for ~45–50% of this cohort vs ~20% in population-based registries. Survival estimates will be optimistic compared to real-world LUAD.
- **Missing stage data:** ~5–10% of records have no AJCC stage documented and are excluded from stratified analyses.
- **Race sample sizes:** Black, Asian, and Other racial groups have small cell sizes in TCGA-LUAD, leading to wide confidence intervals for race-specific hazard ratios.
- **No molecular covariates:** EGFR/KRAS mutation status, PD-L1 expression, and treatment type are not included. These are major confounders in LUAD survival that future work could incorporate via TCGAbiolinks.

---

## References

- Grossman RL, et al. Toward a Shared Vision for Cancer Genomic Data. *NEJM* 2016.
- Colaprico A, et al. TCGAbiolinks: an R/Bioconductor package for integrative analysis of TCGA data. *Nucleic Acids Research* 2016.
- Therneau TM. A Package for Survival Analysis in R. CRAN 2023.
- Kassambara A, et al. survminer: Drawing Survival Curves using ggplot2. CRAN 2021.

---

## Author

Built as a portfolio project demonstrating clinical survival analysis in R.  
Dataset: [TCGA-LUAD via NCI GDC](https://portal.gdc.cancer.gov/projects/TCGA-LUAD)
