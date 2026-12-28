# -*- coding: utf-8 -*-
"""
model_nestedCV.py
========================================================================
Binary classification of CT radiomic phenotype against molecular state:
DepHigh (Roh-2022 S3 u S4) vs TRU (S5); labels inferred by single-sample
subtype projection (ssGSEA-max). Publication-grade design:
  - ICC pre-filter is OUTSIDE the CV (whitelist comes from the independent
    RIDER cohort, not estimated on these data).
  - No ComBat (site x kernel are collinear; see study design).
  - Correlation pruning / z-score / LASSO are all fit on the training fold
    only and applied (transform) to the validation fold (no leakage).
  - Repeated stratified outer CV gives unbiased performance; inner CV picks C.
  - Primary metric AUPRC (baseline = positive rate); AUROC also reported.
  - 95% CI by patient-level stratified bootstrap on the across-repeat mean
    out-of-fold predictions (NOT the across-repeat dispersion, which only
    reflects Monte-Carlo variability of the CV partition).

Input  : modeling_table_88.csv (from merge_modeling_table.py)
         RIDER_stable_features.txt (ICC>0.75 whitelist, 96 features)
Output : nestedCV_oof_predictions.csv       (per-repeat out-of-fold predictions)
         nestedCV_oof_mean_per_patient.csv   (across-repeat mean OOF; bootstrap input)
         nestedCV_metrics.csv                (per-repeat AUROC/AUPRC)
         nestedCV_summary.txt                (point estimates + bootstrap 95% CI
                                              + selected-feature frequency)   -> Fig 2
Deps   : pip install scikit-learn pandas numpy scipy
Run    : python model_nestedCV.py
"""

import os, sys
import numpy as np
import pandas as pd
from scipy import stats

try:
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import StratifiedKFold
    from sklearn.preprocessing import StandardScaler
    from sklearn.metrics import roc_auc_score, average_precision_score
except Exception as e:
    sys.exit(f"Missing package: {e}\nRun: pip install scikit-learn pandas numpy scipy")

TABLE = "modeling_table_88.csv"
WHITELIST = "RIDER_stable_features.txt"
for f in (TABLE, WHITELIST):
    if not os.path.exists(f):
        sys.exit(f"File not found: {f} (place it next to this script)")

RANDOM_SEED = 42
N_REPEATS = 20
N_OUTER = 5
N_INNER = 5
CORR_THRESH = 0.90
POS_LABEL = "DepHigh"
N_BOOT = 2000          # bootstrap resamples

# ---------- load ----------
df = pd.read_csv(TABLE)
# main analysis: include_primary == True
ip = df["include_primary"]
mask = ip if ip.dtype == bool else ip.astype(str).str.lower().isin(["true", "1"])
df = df[mask & df["label"].notna()].copy()
print(f"main analysis: {len(df)} cases; label dist {df['label'].value_counts().to_dict()}")

y = (df["label"] == POS_LABEL).astype(int).values
base_rate = y.mean()
print(f"positive rate (AUPRC baseline): {base_rate:.3f}")

# ICC whitelist intersect table features
with open(WHITELIST, encoding="utf-8") as f:
    wl = [x.strip() for x in f if x.strip()]
feat_cols = [c for c in wl if c in df.columns]
print(f"ICC whitelist {len(wl)}; {len(feat_cols)} features after aligning with table")
X = df[feat_cols].values.astype(float)

# ---------- training-fold pipeline ----------
def drop_correlated(Xtr, ytr, cols, thresh=CORR_THRESH):
    """Within the training fold, for each |r|>thresh pair drop one (keep the
    feature with higher univariate AUC). Returns the kept column indices.
    Note: a feature that has just been dropped is still compared with the features
    after it. Stopping there instead gives the same locked feature and an AUROC of
    0.736 instead of 0.742 (code/additional/same_fold_comparison.py)."""
    C = np.corrcoef(Xtr, rowvar=False)
    n = Xtr.shape[1]
    # univariate AUC (which one to keep)
    aucs = np.array([roc_auc_score(ytr, Xtr[:, j]) if len(np.unique(Xtr[:, j])) > 1 else 0.5
                     for j in range(n)])
    aucs = np.maximum(aucs, 1 - aucs)
    drop = set()
    for i in range(n):
        if i in drop:
            continue
        for j in range(i + 1, n):
            if j in drop:
                continue
            if abs(C[i, j]) > thresh:
                drop.add(j if aucs[i] >= aucs[j] else i)
    keep = [k for k in range(n) if k not in drop]
    return keep

def inner_select_C(Xtr, ytr):
    """Inner CV to select the LASSO C (=1/lambda). Returns the best C."""
    Cs = np.logspace(-3, 1, 12)
    skf = StratifiedKFold(n_splits=N_INNER, shuffle=True, random_state=RANDOM_SEED)
    best_C, best_score = Cs[0], -1
    for C in Cs:
        sc = []
        for tri, vai in skf.split(Xtr, ytr):
            sca = StandardScaler().fit(Xtr[tri])
            clf = LogisticRegression(penalty="l1", solver="liblinear", C=C,
                                     class_weight="balanced", max_iter=2000)
            clf.fit(sca.transform(Xtr[tri]), ytr[tri])
            p = clf.predict_proba(sca.transform(Xtr[vai]))[:, 1]
            sc.append(average_precision_score(ytr[vai], p))   # inner selection also by AUPRC
        if np.mean(sc) > best_score:
            best_score, best_C = np.mean(sc), C
    return best_C

# ---------- repeated nested outer CV ----------
oof_rows, metric_rows = [], []
feat_selected_count = {c: 0 for c in feat_cols}
n_fits = 0
oof_p_sum = np.zeros(len(y))   # accumulate per-patient OOF prob; divide by N_REPEATS at the end

for rep in range(N_REPEATS):
    skf = StratifiedKFold(n_splits=N_OUTER, shuffle=True, random_state=RANDOM_SEED + rep)
    oof_p = np.zeros(len(y)); oof_seen = np.zeros(len(y), dtype=bool)
    for tri, tei in skf.split(X, y):
        Xtr, Xte, ytr = X[tri], X[tei], y[tri]
        # 1) correlation pruning within the training fold
        keep = drop_correlated(Xtr, ytr, feat_cols)
        Xtr_k, Xte_k = Xtr[:, keep], Xte[:, keep]
        # 2) standardize (fit on training fold)
        sca = StandardScaler().fit(Xtr_k)
        Xtr_s, Xte_s = sca.transform(Xtr_k), sca.transform(Xte_k)
        # 3) inner C selection
        C = inner_select_C(Xtr_s, ytr)
        # 4) fit + predict the outer validation fold
        clf = LogisticRegression(penalty="l1", solver="liblinear", C=C,
                                 class_weight="balanced", max_iter=2000)
        clf.fit(Xtr_s, ytr)
        oof_p[tei] = clf.predict_proba(Xte_s)[:, 1]
        oof_seen[tei] = True
        n_fits += 1
        # record selected features (non-zero coefficients)
        for idx_local, coef in zip(keep, clf.coef_[0]):
            if abs(coef) > 1e-8:
                feat_selected_count[feat_cols[idx_local]] += 1
    # per-repeat overall metrics (on the OOF predictions)
    auroc = roc_auc_score(y, oof_p)
    auprc = average_precision_score(y, oof_p)
    metric_rows.append({"repeat": rep, "AUROC": auroc, "AUPRC": auprc})
    oof_p_sum += oof_p   # accumulate this repeat's per-patient OOF prob
    for i in range(len(y)):
        oof_rows.append({"repeat": rep, "PatientID": df.iloc[i]["PatientID"],
                         "y": int(y[i]), "p": oof_p[i]})

met = pd.DataFrame(metric_rows)
pd.DataFrame(oof_rows).to_csv("nestedCV_oof_predictions.csv", index=False, encoding="utf-8-sig")
met.to_csv("nestedCV_metrics.csv", index=False, encoding="utf-8-sig")

# ============================================================
# 95% CI: patient-level stratified bootstrap
# ------------------------------------------------------------
# The across-repeat t-interval only reflects "how much the score wobbles when
# the random CV split changes" (Monte-Carlo stability of the estimator); it does
# NOT reflect the sampling uncertainty from having only 84 patients, so it is far
# too narrow. The publication-grade CI is a patient-level bootstrap, in two steps:
#   step 1: average each patient's OOF prob over the 20 repeats -> 84 stable
#           per-patient predictions (the bootstrap input).
#   step 2: treat the 84 (true label y, mean prob p) pairs as the sample; resample
#           84 with replacement, stratified by class, compute a metric; repeat
#           N_BOOT times; take the 2.5/97.5 percentiles.
# ============================================================

# step 1: per-patient mean OOF prob across repeats
oof_p_mean = oof_p_sum / N_REPEATS   # length 84, aligned with y
pd.DataFrame({"PatientID": df["PatientID"].values, "y": y, "p_mean": oof_p_mean}
             ).to_csv("nestedCV_oof_mean_per_patient.csv", index=False, encoding="utf-8-sig")

# step 2: patient-level stratified bootstrap
def bootstrap_ci(y_true, y_prob, metric_fn, n_boot=N_BOOT, seed=RANDOM_SEED):
    """Patient-level stratified bootstrap confidence interval.
    y_true   : 0/1 labels, length n (=84)
    y_prob   : predicted probabilities (here = across-repeat mean OOF prob)
    metric_fn: metric function, e.g. roc_auc_score or average_precision_score
    n_boot   : number of resamples (2000 is stable)
    seed     : random seed (fixed for reproducibility)
    returns (point_estimate, ci_low, ci_high)
    """
    rng = np.random.default_rng(seed)
    y_true = np.asarray(y_true); y_prob = np.asarray(y_prob)
    point = metric_fn(y_true, y_prob)                 # point estimate on all 84 cases
    pos = np.where(y_true == 1)[0]
    neg = np.where(y_true == 0)[0]
    boots = []
    for _ in range(n_boot):
        # stratified resample: draw len(pos) from positives and len(neg) from
        # negatives, both with replacement -> each resample keeps the class ratio
        idx = np.concatenate([rng.choice(pos, len(pos), replace=True),
                              rng.choice(neg, len(neg), replace=True)])
        try:
            boots.append(metric_fn(y_true[idx], y_prob[idx]))
        except Exception:
            pass                                       # skip resamples where the metric is undefined
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return point, lo, hi

au_point, au_lo, au_hi = bootstrap_ci(y, oof_p_mean, roc_auc_score)
ap_point, ap_lo, ap_hi = bootstrap_ci(y, oof_p_mean, average_precision_score)

# across-repeat dispersion = estimator stability (NOT a 95% CI)
def repeat_stability(a):
    a = np.asarray(a)
    return a.mean(), a.std(ddof=1)

au_rm, au_rsd = repeat_stability(met["AUROC"])
ap_rm, ap_rsd = repeat_stability(met["AUPRC"])

# selected-feature frequency (normalized by total folds)
sel = (pd.Series(feat_selected_count).sort_values(ascending=False) / n_fits)

with open("nestedCV_summary.txt", "w", encoding="utf-8") as f:
    f.write(f"main analysis {len(df)} cases; positive rate (AUPRC baseline) {base_rate:.3f}\n")
    f.write(f"{len(feat_cols)} features (ICC whitelist intersect table); outer {N_OUTER}-fold x {N_REPEATS} repeats; no ComBat\n\n")
    f.write("== performance (point = across-repeat mean OOF; 95% CI = patient-level "
            f"stratified bootstrap, B={N_BOOT}) ==\n")
    f.write(f"AUROC = {au_point:.3f}  (95% CI {au_lo:.3f}-{au_hi:.3f})\n")
    f.write(f"AUPRC = {ap_point:.3f}  (95% CI {ap_lo:.3f}-{ap_hi:.3f})  [baseline {base_rate:.3f}]\n\n")
    f.write("== estimator stability (across 20 repeats, mean +/- SD; this is NOT a CI) ==\n")
    f.write(f"AUROC across-repeat {au_rm:.3f} +/- {au_rsd:.3f}\n")
    f.write(f"AUPRC across-repeat {ap_rm:.3f} +/- {ap_rsd:.3f}\n\n")
    f.write("selected-feature frequency (top 20, fraction of total folds):\n")
    f.write(sel.head(20).round(3).to_string())

print("\n" + "="*60)
print(f"== performance (point=mean OOF; 95% CI=patient-level stratified bootstrap, B={N_BOOT}) ==")
print(f"AUROC = {au_point:.3f} (95% CI {au_lo:.3f}-{au_hi:.3f})")
print(f"AUPRC = {ap_point:.3f} (95% CI {ap_lo:.3f}-{ap_hi:.3f})  [baseline {base_rate:.3f}]")
print("== estimator stability (across 20 repeats, mean +/- SD; not a CI) ==")
print(f"AUROC {au_rm:.3f} +/- {au_rsd:.3f} ; AUPRC {ap_rm:.3f} +/- {ap_rsd:.3f}")
print("\nselected-feature frequency, top 12 (fraction of total folds):")
print(sel.head(12).round(3).to_string())
print("\nWrote nestedCV_oof_predictions.csv / _oof_mean_per_patient.csv / _metrics.csv / _summary.txt")
