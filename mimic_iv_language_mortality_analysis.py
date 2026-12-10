# -*- coding: utf-8 -*-
"""
MIMIC-IV Analysis: Preferred Language and In-Hospital Mortality

Aligned with the Statistical Analysis Plan (SAP):
- Primary Exposure : Preferred language (English vs. Non-English)
- Primary Outcome  : In-hospital mortality (hospital_expire_flag)
- Covariates       : Age, Charlson Comorbidity Index (CCI), Sex, Race,
                     Insurance status, Marital status, Admission type
- Excluded         : Length of stay (LOS is not a baseline covariate)
- Cohorts          :
  1. Primary Cohort    : Index (first) hospital admission per patient (N ~ 223,452)
  2. Secondary Cohort  : All hospital admissions with patient-level clustering
"""

import os
import duckdb
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
import matplotlib.pyplot as plt

import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

# ============================================================
# 0. PATHS & CONSTANTS
# ============================================================
# Update these paths to match your local MIMIC-IV v3.1 directory
DUCKDB_PATH = os.getenv("MIMIC_DUCKDB_PATH", "path/to/mimic.duckdb")
DIAGNOSES_CSV_PATH = os.getenv(
    "MIMIC_DIAGNOSES_PATH", "path/to/mimic-iv-3.1/hosp/diagnoses_icd.csv.gz"
)

SMD_THRESHOLD = 0.10
WEIGHT_THRESHOLDS = [10, 20, 30, 50, 100]

con = duckdb.connect(DUCKDB_PATH)


# ============================================================
# 1. CHARLSON COMORBIDITY INDEX (CCI) DERIVATION (Quan et al., 2005)
# ============================================================
def setup_charlson_table(con, diagnoses_path):
    """
    Derive Charlson Comorbidity Index (CCI) from ICD-9 and ICD-10 diagnosis codes
    based on the validated MIMIC Code Repository (Quan et al., 2005) algorithm.
    """
    print("0. Computing Charlson Comorbidity Index (CCI) from diagnoses_icd...")
    con.sql(f"""
    CREATE OR REPLACE TABLE derived_charlson AS
    WITH diag AS (
        SELECT
            hadm_id,
            CASE WHEN icd_version = 9 THEN icd_code ELSE NULL END AS icd9_code,
            CASE WHEN icd_version = 10 THEN icd_code ELSE NULL END AS icd10_code
        FROM read_csv_auto('{diagnoses_path}')
    ),
    com AS (
        SELECT
            hadm_id,
            MAX(CASE WHEN SUBSTR(icd9_code, 1, 3) IN ('410', '412') OR SUBSTR(icd10_code, 1, 3) IN ('I21', 'I22') OR SUBSTR(icd10_code, 1, 4) = 'I252' THEN 1 ELSE 0 END) AS myocardial_infarct,
            MAX(CASE WHEN SUBSTR(icd9_code, 1, 3) = '428' OR SUBSTR(icd9_code, 1, 5) IN ('39891', '40201', '40211', '40291', '40401', '40403', '40411', '40413', '40491', '40493') OR SUBSTR(icd9_code, 1, 4) BETWEEN '4254' AND '4259' OR SUBSTR(icd10_code, 1, 3) IN ('I43', 'I50') OR SUBSTR(icd10_code, 1, 4) IN ('I099', 'I110', 'I130', 'I132', 'I255', 'I420', 'I425', 'I426', 'I427', 'I428', 'I429', 'P290') THEN 1 ELSE 0 END) AS congestive_heart_failure,
            MAX(CASE WHEN SUBSTR(icd9_code, 1, 3) IN ('440', '441') OR SUBSTR(icd9_code, 1, 4) IN ('0930', '4373', '4471', '5571', '5579', 'V434') OR SUBSTR(icd9_code, 1, 4) BETWEEN '4431' AND '4439' OR SUBSTR(icd10_code, 1, 3) IN ('I70', 'I71') OR SUBSTR(icd10_code, 1, 4) IN ('I731', 'I738', 'I739', 'I771', 'I790', 'I792', 'K551', 'K558', 'K559', 'Z958', 'Z959') THEN 1 ELSE 0 END) AS peripheral_vascular_disease,
            MAX(CASE WHEN SUBSTR(icd9_code, 1, 3) BETWEEN '430' AND '438' OR SUBSTR(icd9_code, 1, 5) = '36234' OR SUBSTR(icd10_code, 1, 3) IN ('G45', 'G46') OR SUBSTR(icd10_code, 1, 3) BETWEEN 'I60' AND 'I69' OR SUBSTR(icd10_code, 1, 4) = 'H340' THEN 1 ELSE 0 END) AS cerebrovascular_disease,
            MAX(CASE WHEN SUBSTR(icd9_code, 1, 3) = '290' OR SUBSTR(icd9_code, 1, 4) IN ('2941', '3312') OR SUBSTR(icd10_code, 1, 3) IN ('F00', 'F01', 'F02', 'F03', 'G30') OR SUBSTR(icd10_code, 1, 4) IN ('F051', 'G311') THEN 1 ELSE 0 END) AS dementia,
            MAX(CASE WHEN SUBSTR(icd9_code, 1, 3) BETWEEN '490' AND '505' OR SUBSTR(icd9_code, 1, 4) IN ('4168', '4169', '5064', '5081', '5088') OR SUBSTR(icd10_code, 1, 3) BETWEEN 'J40' AND 'J47' OR SUBSTR(icd10_code, 1, 3) BETWEEN 'J60' AND 'J67' OR SUBSTR(icd10_code, 1, 4) IN ('I278', 'I279', 'J684', 'J701', 'J703') THEN 1 ELSE 0 END) AS chronic_pulmonary_disease,
            MAX(CASE WHEN SUBSTR(icd9_code, 1, 3) = '725' OR SUBSTR(icd9_code, 1, 4) IN ('4465', '7100', '7101', '7102', '7103', '7104', '7140', '7141', '7142', '7148') OR SUBSTR(icd10_code, 1, 3) IN ('M05', 'M06', 'M32', 'M33', 'M34') OR SUBSTR(icd10_code, 1, 4) IN ('M315', 'M351', 'M353', 'M360') THEN 1 ELSE 0 END) AS rheumatic_disease,
            MAX(CASE WHEN SUBSTR(icd9_code, 1, 3) IN ('531', '532', '533', '534') OR SUBSTR(icd10_code, 1, 3) IN ('K25', 'K26', 'K27', 'K28') THEN 1 ELSE 0 END) AS peptic_ulcer_disease,
            MAX(CASE WHEN SUBSTR(icd9_code, 1, 3) IN ('570', '571') OR SUBSTR(icd9_code, 1, 4) IN ('0706', '0709', '5733', '5734', '5738', '5739', 'V427') OR SUBSTR(icd9_code, 1, 5) IN ('07022', '07023', '07032', '07033', '07044', '07054') OR SUBSTR(icd10_code, 1, 3) IN ('B18', 'K73', 'K74') OR SUBSTR(icd10_code, 1, 4) IN ('K700', 'K701', 'K702', 'K703', 'K709', 'K713', 'K714', 'K715', 'K717', 'K760', 'K762', 'K763', 'K764', 'K768', 'K769', 'Z944') THEN 1 ELSE 0 END) AS mild_liver_disease,
            MAX(CASE WHEN SUBSTR(icd9_code, 1, 4) IN ('2500', '2501', '2502', '2503', '2508', '2509') OR SUBSTR(icd10_code, 1, 4) IN ('E100', 'E101', 'E106', 'E108', 'E109', 'E110', 'E111', 'E116', 'E118', 'E119', 'E120', 'E121', 'E126', 'E128', 'E129', 'E130', 'E131', 'E136', 'E138', 'E139', 'E140', 'E141', 'E146', 'E148', 'E149') THEN 1 ELSE 0 END) AS diabetes_without_cc,
            MAX(CASE WHEN SUBSTR(icd9_code, 1, 4) IN ('2504', '2505', '2506', '2507') OR SUBSTR(icd10_code, 1, 4) IN ('E102', 'E103', 'E104', 'E105', 'E107', 'E112', 'E113', 'E114', 'E115', 'E117', 'E122', 'E123', 'E124', 'E125', 'E127', 'E132', 'E133', 'E134', 'E135', 'E137', 'E142', 'E143', 'E144', 'E145', 'E147') THEN 1 ELSE 0 END) AS diabetes_with_cc,
            MAX(CASE WHEN SUBSTR(icd9_code, 1, 3) IN ('342', '343') OR SUBSTR(icd9_code, 1, 4) IN ('3341', '3440', '3441', '3442', '3443', '3444', '3445', '3446', '3449') OR SUBSTR(icd10_code, 1, 3) IN ('G81', 'G82') OR SUBSTR(icd10_code, 1, 4) IN ('G041', 'G114', 'G801', 'G802', 'G830', 'G831', 'G832', 'G833', 'G834', 'G839') THEN 1 ELSE 0 END) AS paraplegia,
            MAX(CASE WHEN SUBSTR(icd9_code, 1, 3) IN ('582', '585', '586', 'V56') OR SUBSTR(icd9_code, 1, 4) IN ('5880', 'V420', 'V451') OR SUBSTR(icd9_code, 1, 4) BETWEEN '5830' AND '5837' OR SUBSTR(icd9_code, 1, 5) IN ('40301', '40311', '40391', '40402', '40403', '40412', '40413', '40492', '40493') OR SUBSTR(icd10_code, 1, 3) IN ('N18', 'N19') OR SUBSTR(icd10_code, 1, 4) IN ('I120', 'I131', 'N032', 'N033', 'N034', 'N035', 'N036', 'N037', 'N052', 'N053', 'N054', 'N055', 'N056', 'N057', 'N250', 'Z490', 'Z491', 'Z492', 'Z940', 'Z992') THEN 1 ELSE 0 END) AS renal_disease,
            MAX(CASE WHEN SUBSTR(icd9_code, 1, 3) BETWEEN '140' AND '172' OR SUBSTR(icd9_code, 1, 4) BETWEEN '1740' AND '1958' OR SUBSTR(icd9_code, 1, 3) BETWEEN '200' AND '208' OR SUBSTR(icd9_code, 1, 4) = '2386' OR SUBSTR(icd10_code, 1, 3) IN ('C43', 'C88') OR SUBSTR(icd10_code, 1, 3) BETWEEN 'C00' AND 'C26' OR SUBSTR(icd10_code, 1, 3) BETWEEN 'C30' AND 'C34' OR SUBSTR(icd10_code, 1, 3) BETWEEN 'C37' AND 'C41' OR SUBSTR(icd10_code, 1, 3) BETWEEN 'C45' AND 'C58' OR SUBSTR(icd10_code, 1, 3) BETWEEN 'C60' AND 'C76' OR SUBSTR(icd10_code, 1, 3) BETWEEN 'C81' AND 'C85' OR SUBSTR(icd10_code, 1, 3) BETWEEN 'C90' AND 'C97' THEN 1 ELSE 0 END) AS malignant_cancer,
            MAX(CASE WHEN SUBSTR(icd9_code, 1, 4) IN ('4560', '4561', '4562') OR SUBSTR(icd9_code, 1, 4) BETWEEN '5722' AND '5728' OR SUBSTR(icd10_code, 1, 4) IN ('I850', 'I859', 'I864', 'I982', 'K704', 'K711', 'K721', 'K729', 'K765', 'K766', 'K767') THEN 1 ELSE 0 END) AS severe_liver_disease,
            MAX(CASE WHEN SUBSTR(icd9_code, 1, 3) IN ('196', '197', '198', '199') OR SUBSTR(icd10_code, 1, 3) IN ('C77', 'C78', 'C79', 'C80') THEN 1 ELSE 0 END) AS metastatic_solid_tumor,
            MAX(CASE WHEN SUBSTR(icd9_code, 1, 3) IN ('042', '043', '044') OR SUBSTR(icd10_code, 1, 3) IN ('B20', 'B21', 'B22', 'B24') THEN 1 ELSE 0 END) AS aids
        FROM diag
        GROUP BY hadm_id
    ),
    ag AS (
        SELECT
            a.hadm_id,
            CASE WHEN p.anchor_age < 50 THEN 0
                 WHEN p.anchor_age < 60 THEN 1
                 WHEN p.anchor_age < 70 THEN 2
                 WHEN p.anchor_age < 80 THEN 3
                 ELSE 4 END AS age_score
        FROM admissions a
        INNER JOIN patients p ON a.subject_id = p.subject_id
    )
    SELECT
        ad.subject_id,
        ad.hadm_id,
        ag.age_score
        + com.myocardial_infarct + com.congestive_heart_failure
        + com.peripheral_vascular_disease + com.cerebrovascular_disease
        + com.dementia + com.chronic_pulmonary_disease
        + com.rheumatic_disease + com.peptic_ulcer_disease
        + GREATEST(com.mild_liver_disease, 3 * com.severe_liver_disease)
        + GREATEST(2 * com.diabetes_with_cc, com.diabetes_without_cc)
        + GREATEST(2 * com.malignant_cancer, 6 * com.metastatic_solid_tumor)
        + 2 * com.paraplegia + 2 * com.renal_disease
        + 6 * com.aids AS charlson_comorbidity_index
    FROM admissions ad
    LEFT JOIN com ON ad.hadm_id = com.hadm_id
    LEFT JOIN ag ON ad.hadm_id = ag.hadm_id
    """)
    print("✓ derived_charlson table created successfully.")


# ============================================================
# 2. COHORT EXTRACTION (Index Admission / All Admissions)
# ============================================================
def extract_cohort(con, first_admission_only=True):
    """
    Extract MIMIC-IV cohort including derived CCI and excluding LOS.
    """
    qualify_sql = """
    QUALIFY ROW_NUMBER() OVER (
        PARTITION BY p.subject_id 
        ORDER BY a.admittime ASC, a.hadm_id ASC
    ) = 1
    """ if first_admission_only else ""

    query = f"""
    SELECT
        p.subject_id,
        a.hadm_id,
        a.hospital_expire_flag,
        CASE 
            WHEN a.language = 'English' THEN 'English'
            WHEN a.language IS NULL THEN 'Missing Language'
            ELSE 'Non-English'
        END AS language_group,
        p.anchor_age,
        p.gender,
        a.insurance,
        a.marital_status,
        a.admission_type,
        CASE
            WHEN a.race LIKE '%WHITE%' THEN 'White'
            WHEN a.race LIKE '%BLACK%' THEN 'Black'
            WHEN a.race LIKE '%HISPANIC%' OR a.race LIKE '%LATINO%' THEN 'Hispanic'
            WHEN a.race LIKE '%ASIAN%' THEN 'Asian'
            ELSE 'Other / Unknown'
        END AS race_group,
        c.charlson_comorbidity_index AS cci
    FROM patients p
    INNER JOIN admissions a ON p.subject_id = a.subject_id
    LEFT JOIN derived_charlson c ON a.hadm_id = c.hadm_id
    {qualify_sql}
    """
    return con.sql(query).df()


# ============================================================
# 3. BASELINE CHARACTERISTICS & MISSING DATA TABLE (TABLE 1)
# ============================================================
def create_table1(df_raw):
    total_n = len(df_raw)
    eng_df = df_raw[df_raw['language_group'] == 'English']
    ne_df  = df_raw[df_raw['language_group'] == 'Non-English']
    miss_df = df_raw[df_raw['language_group'] == 'Missing Language']
    
    eng_n, ne_n, miss_n = len(eng_df), len(ne_df), len(miss_df)
    t1_records = []

    def add_t1_cont(cat, label, col):
        v_a, v_e, v_n, v_m = df_raw[col], eng_df[col], ne_df[col], miss_df[col]
        smd = abs(v_n.mean() - v_e.mean()) / np.sqrt((v_e.std()**2 + v_n.std()**2)/2) if (v_e.std()>0 and v_n.std()>0) else 0
        t1_records.append({
            'Cat': cat, 'Var': f"{label}, Mean (SD)",
            'Overall': f"{v_a.mean():.1f} ({v_a.std():.1f})",
            'English': f"{v_e.mean():.1f} ({v_e.std():.1f})",
            'NonEnglish': f"{v_n.mean():.1f} ({v_n.std():.1f})",
            'MissingLang': f"{v_m.mean():.1f} ({v_m.std():.1f})",
            'SMD': f"{smd:.2f}"
        })
        m_a, m_e, m_n, m_m = v_a.isna().sum(), v_e.isna().sum(), v_n.isna().sum(), v_m.isna().sum()
        t1_records.append({
            'Cat': cat, 'Var': "  └ Missing, n (%)",
            'Overall': f"{m_a:,} ({m_a/total_n*100:.2f}%)",
            'English': f"{m_e:,} ({m_e/eng_n*100:.2f}%)",
            'NonEnglish': f"{m_n:,} ({m_n/ne_n*100:.2f}%)",
            'MissingLang': f"{m_m:,} ({m_m/miss_n*100:.2f}%)",
            'SMD': '-'
        })

    add_t1_cont('Demographics', 'Age (years)', 'anchor_age')
    add_t1_cont('Clinical Severity', 'Charlson Comorbidity Index (CCI)', 'cci')

    def add_t1_cat(cat, col):
        vals = df_raw[col].dropna().value_counts().index
        for v in vals:
            e_c, n_c = (eng_df[col] == v).sum(), (ne_df[col] == v).sum()
            p_e, p_n = e_c / eng_n, n_c / ne_n
            smd = abs(p_n - p_e) / np.sqrt((p_n*(1-p_n) + p_e*(1-p_e))/2) if (p_n+p_e)>0 else 0
            t1_records.append({
                'Cat': cat, 'Var': f"{col}: {v}, n (%)",
                'Overall': f"{(df_raw[col] == v).sum():,} ({(df_raw[col] == v).sum()/total_n*100:.1f}%)",
                'English': f"{e_c:,} ({p_e*100:.1f}%)",
                'NonEnglish': f"{n_c:,} ({p_n*100:.1f}%)",
                'MissingLang': f"{(miss_df[col] == v).sum():,} ({(miss_df[col] == v).sum()/miss_n*100:.1f}%)",
                'SMD': f"{smd:.2f}"
            })
        m_a, m_e, m_n, m_m = df_raw[col].isna().sum(), eng_df[col].isna().sum(), ne_df[col].isna().sum(), miss_df[col].isna().sum()
        t1_records.append({
            'Cat': cat, 'Var': "  └ Missing / Unknown, n (%)",
            'Overall': f"{m_a:,} ({m_a/total_n*100:.2f}%)",
            'English': f"{m_e:,} ({m_e/eng_n*100:.2f}%)",
            'NonEnglish': f"{m_n:,} ({m_n/ne_n*100:.2f}%)",
            'MissingLang': f"{m_m:,} ({m_m/miss_n*100:.2f}%)",
            'SMD': '-'
        })

    add_t1_cat('Demographics', 'gender')
    add_t1_cat('Demographics', 'race_group')
    add_t1_cat('Socioeconomic Characteristics', 'insurance')
    add_t1_cat('Socioeconomic Characteristics', 'marital_status')
    add_t1_cat('Admission Characteristics', 'admission_type')

    t1_records.append({
        'Cat': 'Primary Outcome', 'Var': 'In-hospital Mortality, n (%)',
        'Overall': f"{df_raw['hospital_expire_flag'].sum():,} ({df_raw['hospital_expire_flag'].sum()/total_n*100:.2f}%)",
        'English': f"{eng_df['hospital_expire_flag'].sum():,} ({eng_df['hospital_expire_flag'].sum()/eng_n*100:.2f}%)",
        'NonEnglish': f"{ne_df['hospital_expire_flag'].sum():,} ({ne_df['hospital_expire_flag'].sum()/ne_n*100:.2f}%)",
        'MissingLang': f"{miss_df['hospital_expire_flag'].sum():,} ({miss_df['hospital_expire_flag'].sum()/miss_n*100:.2f}%)",
        'SMD': '-'
    })

    return pd.DataFrame(t1_records), total_n, eng_n, ne_n, miss_n


# ============================================================
# 4. COMPLETE-CASE DATASET & STATISTICAL HELPER FUNCTIONS
# ============================================================
def create_analysis_dataset(df_raw):
    complete_filter = (
        df_raw["language_group"].isin(["English", "Non-English"])
        & df_raw["insurance"].notna()
        & df_raw["marital_status"].notna()
        & df_raw["race_group"].notna()
        & df_raw["anchor_age"].notna()
        & df_raw["gender"].notna()
        & df_raw["admission_type"].notna()
        & df_raw["cci"].notna()
        & df_raw["hospital_expire_flag"].notna()
    )
    df = df_raw.loc[complete_filter].copy()
    df["non_english"] = (df["language_group"] == "Non-English").astype(int)
    return df

def weighted_mean(x, w):
    return np.sum(w * x) / np.sum(w)

def weighted_variance(x, w):
    mean = weighted_mean(x, w)
    return np.sum(w * (x - mean) ** 2) / np.sum(w)

def calc_smd_cont(x, treat, weights=None):
    if weights is None:
        weights = np.ones(len(x))
    x1, x0 = x[treat == 1], x[treat == 0]
    w1, w0 = weights[treat == 1], weights[treat == 0]
    m1, m0 = weighted_mean(x1, w1), weighted_mean(x0, w0)
    v1, v0 = weighted_variance(x1, w1), weighted_variance(x0, w0)
    pooled_sd = np.sqrt((v1 + v0) / 2)
    return (m1 - m0) / pooled_sd if pooled_sd > 0 else 0.0

def calc_smd_bin(x, treat, weights=None):
    if weights is None:
        weights = np.ones(len(x))
    x1, x0 = x[treat == 1], x[treat == 0]
    w1, w0 = weights[treat == 1], weights[treat == 0]
    p1, p0 = weighted_mean(x1, w1), weighted_mean(x0, w0)
    pooled_p = (p1 + p0) / 2
    denom = np.sqrt(pooled_p * (1 - pooled_p))
    return (p1 - p0) / denom if denom > 0 else 0.0

def calculate_ess(weights):
    return (weights.sum() ** 2) / np.sum(weights ** 2)

def fmt_p(p):
    return "< 0.001" if p < 0.001 else f"{p:.3f}"


# ============================================================
# 5. MAIN STATISTICAL ANALYSIS PIPELINE
# ============================================================
def execute_analysis(df_raw, cohort_name, output_xlsx_path, output_plot_path=None, cluster_by_subject=False):
    print("\n" + "=" * 80)
    print(f"RUNNING PIPELINE: {cohort_name} (Total Extracted: {len(df_raw):,})")
    print("=" * 80)

    # 1. Table 1
    print("1. Generating Table 1 baseline characteristics...")
    df_table1, total_n, eng_n, ne_n, miss_n = create_table1(df_raw)

    # 2. Complete Case Dataset
    print("2. Filtering complete-case dataset...")
    df_clean = create_analysis_dataset(df_raw)
    n_clean = len(df_clean)
    print(f"Analytic N: {n_clean:,} (English: {(df_clean['non_english'] == 0).sum():,}, Non-English: {(df_clean['non_english'] == 1).sum():,})")

    # 3. Unadjusted Logistic Regression
    print("3. Fitting logistic regression models...")
    m_crude = smf.glm("hospital_expire_flag ~ non_english", data=df_clean, family=sm.families.Binomial()).fit()
    or_crude = np.exp(m_crude.params["non_english"])
    ci_crude = np.exp(m_crude.conf_int().loc["non_english"])
    p_crude = m_crude.pvalues["non_english"]

    # 4. Multivariable Logistic Regression
    formula_adj = """
        hospital_expire_flag ~ non_english + anchor_age + cci 
        + C(gender) + C(race_group) + C(insurance) + C(marital_status) 
        + C(admission_type, Treatment(reference='EW EMER.'))
    """
    if cluster_by_subject:
        m_adj = smf.glm(formula_adj, data=df_clean, family=sm.families.Binomial()).fit(
            cov_type="cluster", cov_kwds={"groups": df_clean["subject_id"]}
        )
    else:
        m_adj = smf.glm(formula_adj, data=df_clean, family=sm.families.Binomial()).fit()

    or_adj = np.exp(m_adj.params["non_english"])
    ci_adj = np.exp(m_adj.conf_int().loc["non_english"])
    p_adj = m_adj.pvalues["non_english"]

    ci_df = m_adj.conf_int()
    df_full_params = pd.DataFrame({
        "Parameter": m_adj.params.index,
        "Coefficient": m_adj.params.values,
        "Std Error": m_adj.bse.values,
        "Odds Ratio": np.exp(m_adj.params.values),
        "95% CI Lower": np.exp(ci_df[0].values),
        "95% CI Upper": np.exp(ci_df[1].values),
        "P-value": m_adj.pvalues.values
    })

    # 5. Propensity Score Estimation & Stabilized IPTW Sensitivity Analysis
    print("4. Estimating propensity scores and stabilized IPTW...")
    ps_formula = """
        non_english ~ anchor_age + cci 
        + C(gender) + C(race_group) + C(insurance) + C(marital_status) + C(admission_type)
    """
    ps_model = smf.logit(ps_formula, data=df_clean).fit(disp=False)
    df_clean["ps"] = ps_model.predict(df_clean)

    p_marginal = df_clean["non_english"].mean()
    df_clean["iptw_stabilized"] = np.where(
        df_clean["non_english"] == 1,
        p_marginal / df_clean["ps"],
        (1 - p_marginal) / (1 - df_clean["ps"])
    )
    weights = df_clean["iptw_stabilized"]

    iptw_model = smf.glm(
        "hospital_expire_flag ~ non_english",
        data=df_clean,
        family=sm.families.Binomial(),
        freq_weights=df_clean["iptw_stabilized"]
    )
    if cluster_by_subject:
        iptw_model = iptw_model.fit(cov_type="cluster", cov_kwds={"groups": df_clean["subject_id"]})
    else:
        iptw_model = iptw_model.fit(cov_type="HC1")

    or_iptw = np.exp(iptw_model.params["non_english"])
    ci_iptw = np.exp(iptw_model.conf_int().loc["non_english"])
    p_iptw = iptw_model.pvalues["non_english"]

    # 6. Covariate Balance Assessment (SMD)
    print("5. Assessing covariate balance (SMD)...")
    smd_vars = {"Age": ("cont", "anchor_age"), "CCI": ("cont", "cci")}
    for cvar in ["gender", "race_group", "insurance", "marital_status", "admission_type"]:
        dummies = pd.get_dummies(df_clean[cvar], prefix=cvar, dtype=int)
        for col in dummies.columns:
            df_clean[col] = dummies[col]
            smd_vars[col] = ("bin", col)

    treat_arr = df_clean["non_english"].values
    w_arr = df_clean["iptw_stabilized"].values
    smd_records = []
    for lbl, (vtype, col) in smd_vars.items():
        x = df_clean[col].astype(float).values
        s_bef = calc_smd_cont(x, treat_arr) if vtype == "cont" else calc_smd_bin(x, treat_arr)
        s_aft = calc_smd_cont(x, treat_arr, w_arr) if vtype == "cont" else calc_smd_bin(x, treat_arr, w_arr)
        smd_records.append({
            "Variable": lbl,
            "SMD Before IPTW": s_bef, "SMD After IPTW": s_aft,
            "Absolute SMD Before": abs(s_bef), "Absolute SMD After": abs(s_aft),
            "Balance Status": "Balanced (< 0.10)" if abs(s_aft) < SMD_THRESHOLD else "Imbalanced"
        })
    df_smd = pd.DataFrame(smd_records)
    n_balanced = (df_smd["Absolute SMD After"] < SMD_THRESHOLD).sum()
    n_total_smd = len(df_smd)

    # 7. Love Plot Visualization
    plot_df = df_smd.sort_values("Absolute SMD Before", ascending=True)
    plt.figure(figsize=(9, max(6, len(plot_df) * 0.28)))
    y_pos = np.arange(len(plot_df))

    plt.scatter(plot_df["Absolute SMD Before"], y_pos, color="#D9534F", label="Before IPTW (Unweighted)", s=50, alpha=0.8)
    plt.scatter(plot_df["Absolute SMD After"], y_pos, color="#1F497D", label="After IPTW (Weighted)", s=50, alpha=0.9, marker="s")
    plt.axvline(SMD_THRESHOLD, linestyle="--", color="gray", label=f"Threshold (SMD = {SMD_THRESHOLD})")

    plt.yticks(y_pos, plot_df["Variable"], fontsize=8)
    plt.xlabel("Absolute Standardized Mean Difference (SMD)", fontsize=10)
    plt.ylabel("Covariates", fontsize=10)
    plt.title(f"Covariate Balance Before and After IPTW\n{cohort_name}", fontsize=11, fontweight="bold", color="#1F497D")
    plt.legend(loc="lower right", frameon=True)
    plt.grid(axis="x", linestyle=":", alpha=0.6)
    plt.tight_layout()

    if output_plot_path:
        plt.savefig(output_plot_path, dpi=300)
        print(f"✓ Love Plot saved: {output_plot_path}")
    plt.close()

    # 8. Export Formatted Excel Report
    print(f"6. Exporting Excel report: {output_xlsx_path}")
    wb = openpyxl.Workbook()

    HEADER_FILL = PatternFill(start_color="1F497D", end_color="1F497D", fill_type="solid")
    HEADER_FONT = Font(name="Arial", size=10, bold=True, color="FFFFFF")
    SUBHEADER_FILL = PatternFill(start_color="DCE6F1", end_color="DCE6F1", fill_type="solid")
    SUBHEADER_FONT = Font(name="Arial", size=10, bold=True, color="1F497D")
    TITLE_FONT = Font(name="Arial", size=13, bold=True, color="1F497D")
    REGULAR_FONT = Font(name="Arial", size=9)
    BOLD_FONT = Font(name="Arial", size=9, bold=True)
    ITALIC_FONT = Font(name="Arial", size=9, italic=True, color="595959")
    THIN_BORDER = Border(
        left=Side(style='thin', color='D9D9D9'), right=Side(style='thin', color='D9D9D9'),
        top=Side(style='thin', color='D9D9D9'), bottom=Side(style='thin', color='D9D9D9')
    )

    # Sheet 1: Model Summary
    ws1 = wb.active
    ws1.title = "Primary & IPTW Summary"
    ws1["B2"] = f"MIMIC-IV Analysis: {cohort_name}"
    ws1["B2"].font = TITLE_FONT

    headers_m1 = ["Model Name", "Analysis Type", "Sample Size (N)", "Odds Ratio (95% CI)", "P-value", "Adjustment / Specification"]
    for col_idx, h in enumerate(headers_m1, start=2):
        c = ws1.cell(row=4, column=col_idx, value=h)
        c.fill, c.font, c.alignment, c.border = HEADER_FILL, HEADER_FONT, Alignment(horizontal="center", vertical="center"), THIN_BORDER

    summary_rows = [
        ("Model 1: Unadjusted", "Unadjusted Logistic Regression", f"{n_clean:,}", f"{or_crude:.3f} ({ci_crude[0]:.3f} - {ci_crude[1]:.3f})", fmt_p(p_crude), "None"),
        ("Model 2: Multivariable Adjusted", "Multivariable Logistic Regression (GLM)", f"{n_clean:,}", f"{or_adj:.3f} ({ci_adj[0]:.3f} - {ci_adj[1]:.3f})", fmt_p(p_adj), "Age, CCI, Gender, Race, Insurance, Marital Status, Admission Type"),
        ("Model 3: IPTW Sensitivity", "Stabilized IPTW Weighted GLM", f"{n_clean:,}", f"{or_iptw:.3f} ({ci_iptw[0]:.3f} - {ci_iptw[1]:.3f})", fmt_p(p_iptw), "Stabilized IPTW; robust/cluster-robust standard errors")
    ]
    for r_idx, row in enumerate(summary_rows, start=5):
        for c_idx, val in enumerate(row, start=2):
            cell = ws1.cell(row=r_idx, column=c_idx, value=val)
            cell.font = BOLD_FONT if c_idx in [2, 5] else REGULAR_FONT
            cell.border = THIN_BORDER
            cell.alignment = Alignment(horizontal="left" if c_idx in [2, 3, 7] else "center", vertical="center")

    # Sheet 2: Table 1 Baseline
    ws2 = wb.create_sheet(title="Table 1 Baseline")
    ws2["B2"] = f"Table 1: Baseline Characteristics ({cohort_name})"
    ws2["B2"].font = TITLE_FONT

    headers_t1 = ["Variable", f"Overall\n(N={total_n:,})", f"English\n(N={eng_n:,})", f"Non-English\n(N={ne_n:,})", f"Missing Language\n(N={miss_n:,})", "Eng vs Non-Eng\nSMD"]
    for col_idx, h in enumerate(headers_t1, start=2):
        c = ws2.cell(row=4, column=col_idx, value=h)
        c.fill, c.font, c.alignment, c.border = HEADER_FILL, HEADER_FONT, Alignment(horizontal="center", vertical="center", wrap_text=True), THIN_BORDER

    cur_cat, r_idx = "", 5
    for _, r in df_table1.iterrows():
        if r['Cat'] != cur_cat:
            cur_cat = r['Cat']
            ws2.merge_cells(start_row=r_idx, start_column=2, end_row=r_idx, end_column=7)
            cell_c = ws2.cell(row=r_idx, column=2, value=cur_cat)
            cell_c.font, cell_c.fill = SUBHEADER_FONT, SUBHEADER_FILL
            for col in range(2, 8): ws2.cell(row=r_idx, column=col).border = THIN_BORDER
            r_idx += 1
        vals = [r['Var'], r['Overall'], r['English'], r['NonEnglish'], r['MissingLang'], r['SMD']]
        for c_idx, val in enumerate(vals, start=2):
            cell = ws2.cell(row=r_idx, column=c_idx, value=val)
            cell.font = ITALIC_FONT if "Missing" in r['Var'] else REGULAR_FONT
            cell.border = THIN_BORDER
            cell.alignment = Alignment(horizontal="left" if c_idx == 2 else "center", vertical="center")
        r_idx += 1

    # Sheet 3: Full Model Covariates
    ws3 = wb.create_sheet(title="Full Model Covariates")
    ws3["B2"] = "Multivariable Logistic Regression: Full Parameter Estimates"
    ws3["B2"].font = TITLE_FONT
    for col_idx, h in enumerate(df_full_params.columns, start=2):
        c = ws3.cell(row=4, column=col_idx, value=h)
        c.fill, c.font, c.alignment, c.border = HEADER_FILL, HEADER_FONT, Alignment(horizontal="center", vertical="center"), THIN_BORDER
    for r_idx, row in enumerate(df_full_params.itertuples(index=False), start=5):
        for c_idx, val in enumerate(row, start=2):
            val_fmt = round(float(val), 4) if isinstance(val, (float, np.floating)) else val
            cell = ws3.cell(row=r_idx, column=c_idx, value=val_fmt)
            cell.font = BOLD_FONT if row[0] == "non_english" else REGULAR_FONT
            cell.border = THIN_BORDER
            cell.alignment = Alignment(horizontal="left" if c_idx == 2 else "center", vertical="center")

    # Sheet 4: IPTW Balance
    ws4 = wb.create_sheet(title="IPTW Balance (SMD)")
    ws4["B2"] = "IPTW Covariate Balance (SMD) & Diagnostics"
    ws4["B2"].font = TITLE_FONT
    for col_idx, h in enumerate(df_smd.columns, start=2):
        c = ws4.cell(row=4, column=col_idx, value=h)
        c.fill, c.font, c.alignment, c.border = HEADER_FILL, HEADER_FONT, Alignment(horizontal="center", vertical="center"), THIN_BORDER
    for r_idx, row in enumerate(df_smd.itertuples(index=False), start=5):
        for c_idx, val in enumerate(row, start=2):
            val_fmt = round(float(val), 4) if isinstance(val, (float, np.floating)) else val
            cell = ws4.cell(row=r_idx, column=c_idx, value=val_fmt)
            cell.font, cell.border = REGULAR_FONT, THIN_BORDER
            cell.alignment = Alignment(horizontal="left" if c_idx in [2, 7] else "center", vertical="center")

    for sheet in wb.worksheets:
        for col in sheet.columns:
            max_len = 0
            col_letter = get_column_letter(col[0].column)
            for cell in col:
                if cell.row < 3: continue
                val_str = str(cell.value or '')
                for l in val_str.split('\n'):
                    max_len = max(max_len, len(l))
            sheet.column_dimensions[col_letter].width = min(max(max_len + 3, 13), 50)

    wb.save(output_xlsx_path)
    print(f"✓ Excel report saved: {output_xlsx_path}")
    print(f"Balanced covariates (|SMD| < 0.10): {n_balanced} / {n_total_smd}")


# ============================================================
# 6. MAIN EXECUTION
# ============================================================
if __name__ == "__main__":
    setup_charlson_table(con, DIAGNOSES_CSV_PATH)

    # Primary Cohort: First (index) hospital admission only
    df_primary = extract_cohort(con, first_admission_only=True)
    execute_analysis(
        df_primary,
        cohort_name="First Hospital Admissions (Primary Cohort)",
        output_xlsx_path="MIMIC_IV_Primary_First_Admission.xlsx",
        output_plot_path="Love_Plot_Primary_First_Admission.png",
        cluster_by_subject=False
    )
