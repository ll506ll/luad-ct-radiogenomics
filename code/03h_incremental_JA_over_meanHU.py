## ============================================================
## 03h_incremental_JA_over_meanHU.py
## Imaging arm - incremental value of JointAverage over mean attenuation (ARISE rec. 12)
##
## Tests whether the GLCM feature original_glcm_JointAverage adds value over mean
## CT attenuation (original_firstorder_Mean): out-of-fold AUROC/AUPRC of meanHU
## vs meanHU+JA, a likelihood-ratio test for JA's independent contribution, and a
## DeLong test for the AUROC difference.
##
## Input  : modeling_table_88.csv
##            Sources/versions: see DATA_SOURCES.md (#NSCLC-Radiogenomics)
## Output : console summary (OOF AUROC/AUPRC; LRT chi2/p; DeLong p)
## Role   : imaging arm - JointAverage-over-mean-attenuation incremental test
## Method : nested-CV OOF logistic; likelihood-ratio test; DeLong test. stochastic
## Deps   : pip install scikit-learn pandas numpy scipy
## Run    : python 03h_incremental_JA_over_meanHU.py   (run in the folder holding 03a/03b outputs)
## Env    : Python 3. No data redistributed here; see DATA_SOURCES.md.
## ============================================================
import sys, re
import numpy as np, pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score, average_precision_score

TABLE = "modeling_table_88.csv"
SEED, N_OUTER, N_REPEATS, POS = 42, 5, 20, "DepHigh"

df = pd.read_csv(TABLE)
ip = df["include_primary"]
mask = ip if ip.dtype == bool else ip.astype(str).str.lower().isin(["true", "1"])
df = df[mask & df["label"].notna()].copy().reset_index(drop=True)
y = (df["label"] == POS).astype(int).values
JA   = "original_glcm_JointAverage"
MEAN = "original_firstorder_Mean"
for c in (JA, MEAN):
    if c not in df.columns: sys.exit(f"column not found: {c}")
print(f"n={len(y)}, events={y.sum()}  | features: {MEAN}, {JA}")

def oof_prob(cols):
    """Repeated nested-CV out-of-fold probabilities for a logistic model on `cols`."""
    X = df[cols].values.astype(float)
    P = np.zeros((N_REPEATS, len(y)))
    for r in range(N_REPEATS):
        skf = StratifiedKFold(N_OUTER, shuffle=True, random_state=SEED + r)
        for tri, tei in skf.split(X, y):
            s = StandardScaler().fit(X[tri])
            clf = LogisticRegression(class_weight="balanced", max_iter=5000).fit(s.transform(X[tri]), y[tri])
            P[r, tei] = clf.predict_proba(s.transform(X[tei]))[:, 1]
    return P.mean(axis=0)   # mean OOF prob per patient across repeats

p_mean = oof_prob([MEAN])
p_both = oof_prob([MEAN, JA])

# ---- (1) OOF AUROC / AUPRC ----
def rep_metrics(cols):
    X = df[cols].values.astype(float); aurocs, auprcs = [], []
    for r in range(N_REPEATS):
        skf = StratifiedKFold(N_OUTER, shuffle=True, random_state=SEED + r); oof = np.zeros(len(y))
        for tri, tei in skf.split(X, y):
            s = StandardScaler().fit(X[tri])
            clf = LogisticRegression(class_weight="balanced", max_iter=5000).fit(s.transform(X[tri]), y[tri])
            oof[tei] = clf.predict_proba(s.transform(X[tei]))[:, 1]
        aurocs.append(roc_auc_score(y, oof)); auprcs.append(average_precision_score(y, oof))
    return np.mean(aurocs), np.std(aurocs), np.mean(auprcs), np.std(auprcs)

for name, cols in [("meanHU", [MEAN]), ("meanHU+JA", [MEAN, JA])]:
    a, asd, p, psd = rep_metrics(cols)
    print(f"  {name:10s}  AUROC {a:.3f} (SD {asd:.3f})  AUPRC {p:.3f} (SD {psd:.3f})")

# ---- (2) Likelihood-ratio test (full sample, nested logistic) ----
def loglik(cols):
    X = df[cols].values.astype(float); Xs = StandardScaler().fit_transform(X)
    clf = LogisticRegression(class_weight=None, max_iter=5000, C=1e6).fit(Xs, y)  # ~unpenalised for LRT
    p = np.clip(clf.predict_proba(Xs)[:, 1], 1e-9, 1 - 1e-9)
    return np.sum(y * np.log(p) + (1 - y) * np.log(1 - p))
ll_m = loglik([MEAN]); ll_b = loglik([MEAN, JA])
lr = 2 * (ll_b - ll_m); p_lrt = stats.chi2.sf(lr, df=1)
print(f"\nLikelihood-ratio test (JA added over meanHU): chi2(1)={lr:.2f}, p={p_lrt:.3g}")

# ---- (3) DeLong test for correlated ROC curves (meanHU vs meanHU+JA, OOF) ----
def delong(y_true, p1, p2):
    y_true = np.asarray(y_true); pos = y_true == 1; neg = ~pos
    m, n = pos.sum(), neg.sum()
    def midrank(x):
        o = np.argsort(x); r = np.empty(len(x)); x_sorted = x[o]
        i = 0
        while i < len(x):
            j = i
            while j < len(x) and x_sorted[j] == x_sorted[i]: j += 1
            r[o[i:j]] = 0.5 * (i + j - 1) + 1; i = j
        return r
    def auc_var(p):
        xp, yn = p[pos], p[neg]
        tx, ty, tz = midrank(xp), midrank(yn), midrank(np.r_[xp, yn])
        auc = (tz[:m].sum() - m * (m + 1) / 2) / (m * n)
        v01 = (tz[:m] - tx) / n; v10 = 1 - (tz[m:] - ty) / m
        return auc, v01, v10
    a1, v01_1, v10_1 = auc_var(p1); a2, v01_2, v10_2 = auc_var(p2)
    s01 = np.cov(np.c_[v01_1, v01_2].T); s10 = np.cov(np.c_[v10_1, v10_2].T)
    S = s01 / m + s10 / n
    var = S[0, 0] + S[1, 1] - 2 * S[0, 1]
    z = (a2 - a1) / np.sqrt(var) if var > 0 else 0.0
    return a1, a2, 2 * stats.norm.sf(abs(z))
a1, a2, p_dl = delong(y, p_mean, p_both)
print(f"DeLong (OOF AUROC meanHU vs meanHU+JA): {a1:.3f} vs {a2:.3f}, p={p_dl:.3g}")

print("\nReading: if (1) OOF AUROC(meanHU+JA) > meanHU AND (2)/(3) significant")
print("-> JA adds independent value over density (option A survivable).")
print("Otherwise -> JA and mean-HU are collinear equivalents (option B: make no claim of superiority over mean attenuation).")
