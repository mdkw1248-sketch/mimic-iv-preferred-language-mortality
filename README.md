# Association Between Preferred Language and In-Hospital Mortality: A Retrospective Cohort Study Using MIMIC-IV

This repository contains the data extraction and statistical analysis code for evaluating the association between preferred language (English vs. Non-English) and in-hospital mortality among hospitalized patients in the MIMIC-IV (version 3.1) database.

## Preregistration
The study protocol and Statistical Analysis Plan (SAP) were preregistered on the Open Science Framework (OSF):
- **OSF Registration:** [10.17605/OSF.IO/JN5XM]

## Data Access
This study uses the **MIMIC-IV v3.1** database. Due to data use agreements, raw patient data are not included in this repository. Researchers can request access to MIMIC-IV via [PhysioNet](https://physionet.org/content/mimiciv/3.1/) after completing the required credentialing and data use agreement.

## Repository Structure
- `01_cohort_and_cci.py`: Extracts index (first) hospital admissions, cleans demographic/clinical covariates, and calculates the Charlson Comorbidity Index (CCI) using DuckDB.
- `02_baseline_table.py`: Generates baseline characteristics and missing data summaries (Table 1/2) with standardized mean differences (SMDs).
- `03_statistical_analysis.py`: Performs multivariable logistic regression (GLM) and stabilized inverse probability of treatment weighting (IPTW) sensitivity analyses.

## Environment & Requirements
- Python 3.12
- Key libraries: `duckdb`, `pandas`, `numpy`, `statsmodels`, `scikit-learn`, `openpyxl`

Install dependencies via:
```bash
pip install -r requirements.txt

#### ② `requirements.txt`
```text
duckdb
numpy
pandas
statsmodels
scikit-learn
openpyxl
