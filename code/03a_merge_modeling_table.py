# -*- coding: utf-8 -*-
"""
merge_modeling_table.py
================================================================================
Build the modeling table by joining, per patient ID:
  radiomics_features_88.csv (PatientID + 107 PyRadiomics features)
  + A3_final_labels_88.csv  (Sample -> PatientID; label; include_primary)
  + seg_referenced_ct_params.csv (kernel and manufacturer of the segmented CT series, from 02a)
  + clinical table          (Case ID = R01-xxx; Patient affiliation = site; survival)

Input  : radiomics_features_88.csv, seg_referenced_ct_params.csv, A3_final_labels_88.csv,
         clinical CSV (NSCLC Radiogenomics DATA_LABELS export)
Output : modeling_table_88.csv  (fed to model_nestedCV.py / model_crosssite.py)
         + console audit: clinical-table hit count, site distribution, label
           distribution, raw kernel distribution, manufacturer, site x kernel.
Note   : the reconstruction kernel is recorded as a candidate acquisition
         covariate only; harmonization (e.g. ComBat) is NOT applied downstream
         (site x kernel are collinear; see study design).
Deps   : pip install pandas
Run    : python merge_modeling_table.py
"""

import os, sys
import pandas as pd
pd.set_option("display.max_columns", 60); pd.set_option("display.width", 240)

# ==== CONFIG: edit to point at your local copies of the public source files ====
F = {
    "feat":  "radiomics_features_88.csv",
    "ctp":   "seg_referenced_ct_params.csv",   # from 02a
    "lab":   "A3_final_labels_88.csv",
    "clin":  "NSCLCR01Radiogenomic_DATA_LABELS_2018-05-22_1500-shifted.csv",
}
for k, p in F.items():
    if not os.path.exists(p):
        sys.exit(f"File not found [{k}]: {p}")

feat = pd.read_csv(F["feat"])
ctp  = pd.read_csv(F["ctp"])
lab  = pd.read_csv(F["lab"])
clin = pd.read_csv(F["clin"], encoding="utf-8-sig", low_memory=False)

print(f"features {feat.shape}; ct_params {ctp.shape}; labels {lab.shape}; clinical {clin.shape}")

# ---- labels: Sample -> PatientID, keep label + include_primary ----
lab = lab.rename(columns={"Sample": "PatientID"})
keep_lab = ["PatientID", "label", "include_primary"]
keep_lab = [c for c in keep_lab if c in lab.columns]
lab = lab[keep_lab]

# ---- kernel and manufacturer of the CT series that each segmentation was drawn on ----
assert ctp["PatientID"].is_unique, "expected one segmented series per patient"
kern = ctp[["PatientID", "ConvolutionKernel", "Manufacturer"]].rename(columns={"ConvolutionKernel": "kernel_raw"})

# ---- clinical: Case ID matches R01-xxx directly; take site + survival ----
clin = clin.rename(columns={"Case ID": "PatientID"})
clin_cols = {
    "PatientID": "PatientID",
    "Patient affiliation": "site",
    "Survival Status": "vital_status",
    "Time to Death (days)": "time_to_death_days",
    "Date of Last Known Alive": "last_alive",
    "Recurrence": "recurrence",
}
clin_cols = {k: v for k, v in clin_cols.items() if k in clin.columns}
clin_s = clin[list(clin_cols.keys())].rename(columns=clin_cols)

# ---- merge ----
m = feat.merge(lab, on="PatientID", how="left")
m = m.merge(kern, on="PatientID", how="left")
m = m.merge(clin_s, on="PatientID", how="left")

m.to_csv("modeling_table_88.csv", index=False, encoding="utf-8-sig")
print(f"\nWrote modeling_table_88.csv ({m.shape[0]} rows x {m.shape[1]} cols)")

# ---- audit prints ----
print("\n=== (1) clinical-table hits (verify R01 matches directly, no AMC mapping) ===")
hit = m["site"].notna().sum()
print(f"   matched to clinical/site: {hit} / {len(m)}")
if hit < len(m):
    miss = m.loc[m["site"].isna(), "PatientID"].tolist()
    print(f"   unmatched: {miss}")

print("\n=== (2) site distribution (for cross-site validation) ===")
print(m["site"].value_counts(dropna=False).to_dict())

print("\n=== (3) label distribution (main analysis) ===")
if "include_primary" in m.columns:
    main = m[m["include_primary"] == True] if m["include_primary"].dtype == bool \
           else m[m["include_primary"].astype(str).str.lower().isin(["true","1"])]
    print(f"   include_primary main analysis: {len(main)} cases; label dist {main['label'].value_counts().to_dict()}")
print(f"   all 88 label dist: {m['label'].value_counts(dropna=False).to_dict()}")

print("\n=== (4) raw kernel distribution (basis for any sharp/smooth grouping) ===")
print(m["kernel_raw"].value_counts(dropna=False))
print("\n=== (4b) manufacturer distribution ===")
print(m["Manufacturer"].value_counts(dropna=False))

print("\n=== (5) site x kernel cross-tab (whether site co-varies with kernel) ===")
print(pd.crosstab(m["site"], m["kernel_raw"], dropna=False))
