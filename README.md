# DrugOmics

## Medication Patterns and Their Metabolomic Consequences in the KORA FF4 Cohort

This repository contains the R code accompanying my Master's thesis in Epidemiology at Ludwig-Maximilians-Universität München (LMU Munich).

The study investigates medication-use patterns in the KORA FF4 cohort using archetypoidal analysis and examines their associations with plasma metabolomics.
## Software Requirements

The analyses were performed in **R**.

Major R packages include:

- tidyverse
- dplyr
- archetypes
- ggplot2
- ComplexHeatmap
- circlize
- broom
- flextable
- writexl
- readxl

**Repository Status:** Private (shared only with thesis supervisors during manuscript preparation)

## Project Overview

### Objectives

The objectives of this project are to:

- identify clinically meaningful medication-use patterns using archetypoidal analysis;
- investigate metabolomic signatures associated with medication patterns;
- evaluate metabolomic associations with polypharmacy;
- compare medication-pattern associations with individual medication classes.

### Study Population

- Cohort: KORA FF4
- Study design: Population-based cohort study
- Statistical software: R

## Repository Structure

The repository is organised according to the analytical workflow.

## Analysis Workflow

### 01_data_preprocessing.R

This script includes for data preprocessing for cluster analysis in which data are cleaned,recoded and renamed to
produce the analytical sample used in downstream clustering and association analysis

Main steps include:


- Load the required R packages.
- Import the KORA FF4 clinical and medication datasets.
- Rename variables to human-readable names.
- Remove duplicate medications, contraceptives, and medications used for acute conditions.
- Remove participants with excessive missing data.
- Calculate medication prevalence and exclude low-prevalence medications.
- Perform correlation analysis and remove highly correlated medication variables.
- Derive disease indicators, demographic variables, and age categories.
- Exclude participants with no recorded medication use.
- Generate baseline descriptive statistics.
- Produce **Table 1** describing participant characteristics.

### 02_archetypoidal_clustering.R

This script identifies medication-use patterns using archetypoidal analysis.

Main steps include:
- Load custom source functions.
- Prepare the medication matrix for clustering.
- Perform archetypoidal clustering analysis.
- Evaluate the optimal number of archetypes using scree plots.
- Assess cluster stability using bootstrap analysis.
- Fit the final archetypoidal clustering model.
- Assign participants to medication-pattern clusters based on a maximum alpha coefficient ≥ 0.5.
- Calculate archetype coefficients.
- Visualize medication clusters using UMAP.
- Generate cluster summaries and medication prevalence plots.
- Compare clinical characteristics and medication patterns across clusters.

### 03_metabolomic_analysis.R

This script evaluates associations between medication patterns and plasma metabolites.

Main steps include:

- Fit linear regression models for each metabolite.
- Assess associations between archetype coefficients (0–1) and metabolite concentrations, adjusted for age, sex, and BMI.
- Evaluate associations between individual drug classes and metabolites using the basic model (adjusted for age, sex, and BMI).
- Evaluate associations between individual drug classes and metabolites using the fully adjusted model (age, sex, BMI, and co-medications).
- Assess associations between polypharmacy and metabolites.
- Apply multiple-testing correction.
- Generate result tables.
- Create ComplexHeatmap visualizations.

### Functions.R

This script contains the source code (Archetypoidal functions) provided by the author and the custom functions that are created and used in this analysis.


  ## Repository Structure

The repository is organised according to the analytical workflow.

```text
DrugOmics/
│
├── README.md
├── R/
│   ├── 01_data_preprocessing.R
│   ├── 02_archetypoidal_clustering.R
│   ├── 03_metabolomic_analysis.R
│   └── custom_functions.R
│
├── outputs/
│   ├── figures/
│   └── tables/
│
├── supplementary/
│
└── .gitignore
```
## Author

**Author:** Sowjanya Batchu

**Degree:** Master of Science in Epidemiology

**Institution:** Ludwig-Maximilians-Universität München

**Cooperating Institution:** Helmholtz Munich

**Supervisor:** Dr. Sapna Sharma

**Repository Status:** Private (shared only with thesis supervisors during manuscript preparation)










