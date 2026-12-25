## ============================================================
## 03g_nonradiomics_baseline.py
## Imaging arm - non-radiomics comparators (ARISE rec. 12)
##
## Fits simple non-texture baselines (mean CT attenuation; tumour volume) with
## the same nested-CV + CV-OOF Platt calibration as the locked signature, to
## support the added-value comparison against the GLCM texture signature at the
## discrimination (AUROC/AUPRC) and clinical-utility (decision curve) levels.
##
## Input  : modeling_table_88.csv (PatientID, label, include_primary,
##          original_firstorder_Mean, original_shape_MeshVolume)
##            Sources/versions: see DATA_SOURCES.md (#NSCLC-Radiogenomics)
## Output : baseline_oof_per_patient.csv (PatientID, y, p_meanHU, p_volume)
## Role   : imaging arm - non-radiomics baseline comparators
## Method : single-feature logistic; nested-CV OOF with CV-OOF Platt calibration. stochastic
## Deps   : pip install scikit-learn pandas numpy
## Run    : python 03g_nonradiomics_baseline.py   (run in the folder holding 03a/03b outputs)
## Env    : Python 3. No data redistributed here; see DATA_SOURCES.md.
## ============================================================
import sys, re
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.calibration import CalibratedClassifierCV
from sklearn.metrics import roc_auc_score, average_precision_score

TABLE = "modeling_table_88.csv"
SEED, N_OUTER, POS = 42, 5, "DepHigh"

df = pd.read_csv(TABLE)
ip = df["include_primary"]
mask = ip if ip.dtype == bool else ip.astype(str).str.lower().isin(["true", "1"])
df = df[mask & df["label"].notna()].copy().reset_index(drop=True)
y = (df["label"] == POS).astype(int).values
print(f"n={len(y)}, events(DepHigh)={y.sum()}")

# --- auto-detect baseline feature columns ---
def pick(colnames, prefer, pattern):
    for p in prefer:
        if p in colnames: return p
    hits = [c for c in colnames if re.search(pattern, c, re.IGNORECASE)]
    return hits[0] if hits else None

meanHU_col = pick(df.columns, ["original_firstorder_Mean"], r"firstorder.*mean$")
vol_col    = pick(df.columns, ["original_shape_MeshVolume", "original_shape_VoxelVolume"], r"shape.*volume")
print(f"mean-HU column : {meanHU_col}")
print(f"volume column  : {vol_col}")
if meanHU_col is None:
    sys.exit("mean-HU column not found; check modeling_table_88 column names.")

def cvoof_calibrated(x):
    """CV-OOF Platt-calibrated probability for a single feature (mirrors 03c)."""
    X = x.reshape(-1, 1).astype(float)
    Xs = StandardScaler().fit(X).transform(X)   # scaling parallel to main model
    skf = StratifiedKFold(N_OUTER, shuffle=True, random_state=SEED)
    p = np.zeros(len(y))
    for tri, tei in skf.split(Xs, y):
        c = CalibratedClassifierCV(
            LogisticRegression(class_weight="balanced", max_iter=5000),
            method="sigmoid", cv=5)
        c.fit(Xs[tri], y[tri])
        p[tei] = c.predict_proba(Xs[tei])[:, 1]
    return p

out = pd.DataFrame({"PatientID": df["PatientID"].values, "y": y})
for name, col in [("meanHU", meanHU_col), ("volume", vol_col)]:
    if col is None:
        print(f"[skip] {name}: column not found"); continue
    p = cvoof_calibrated(df[col].values)
    out[f"p_{name}"] = p
    print(f"{name:8s} ({col}): AUROC={roc_auc_score(y,p):.3f}  AUPRC={average_precision_score(y,p):.3f}")

out.to_csv("baseline_oof_per_patient.csv", index=False, encoding="utf-8-sig")
print("\nWrote baseline_oof_per_patient.csv")
print("Reference (locked GLCM signature, from 03b/03g): AUROC 0.742, AUPRC 0.442")
