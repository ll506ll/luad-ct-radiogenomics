"""
interval_sensitivity.py
Sensitivity of the classification results to the CT-to-surgery interval (Section 3.2).

Re-evaluates the published out-of-fold predictions, and refits the whole nested cross-validation (as in 03b), after
excluding patients with an interval above 180 or 90 days. Repeats the adjusted likelihood-ratio tests.

Input  : as for kernel_ggo_adjustment.py, plus results/nestedCV_oof_mean_per_patient.csv, RIDER_stable_features.txt
Output : results/additional/interval_sensitivity.csv, interval_sensitivity_adjusted.csv
Deps   : scikit-learn
Run    : python code/additional/interval_sensitivity.py   (several minutes)
Notes  : post hoc; seed 42.
"""
import inspect
import warnings

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler

from _common import OUT, RESULTS, load_imaging_cohort, lrt, primary

warnings.filterwarnings("ignore")
P = primary(load_imaging_cohort())
oof = pd.read_csv(f"{RESULTS}/nestedCV_oof_mean_per_patient.csv", encoding="utf-8-sig").set_index("PatientID")
P["p_mean"] = P.PatientID.map(oof.p_mean)
assert (P.y.values == P.PatientID.map(oof.y).values).all()
FEATURES = [x.strip() for x in open(f"{RESULTS}/RIDER_stable_features.txt", encoding="utf-8-sig") if x.strip()]
SUBSETS = (("all", np.inf), ("<=180 days", 180), ("<=90 days", 90))
print("Interval, median and range:", P.interval.median(), P.interval.min(), P.interval.max(), "| >180 days:", (P.interval > 180).sum())


def boot_ci(y, s, metric, n_boot=2000):
    rng = np.random.default_rng(42)
    a, b = np.where(y == 1)[0], np.where(y == 0)[0]
    v = [metric(y[i], s[i]) for i in (np.r_[rng.choice(a, len(a)), rng.choice(b, len(b))] for _ in range(n_boot))]
    return np.percentile(v, [2.5, 97.5])


def prune(X, y, threshold=0.9):
    """Drop the feature with the lower univariate AUROC from each pair with |Pearson r| above the threshold."""
    C = np.abs(np.corrcoef(X, rowvar=False))
    a = np.array([roc_auc_score(y, X[:, j]) for j in range(X.shape[1])])
    a, drop = np.maximum(a, 1 - a), set()
    for i in range(X.shape[1]):
        if i in drop:
            continue
        for j in range(i + 1, X.shape[1]):
            if j not in drop and C[i, j] > threshold:
                drop.add(j if a[i] >= a[j] else i)
    return [k for k in range(X.shape[1]) if k not in drop]


def l1_model(C):
    # scikit-learn 1.8 replaced penalty="l1" by l1_ratio=1
    new = inspect.signature(LogisticRegression).parameters["penalty"].default == "deprecated" \
        if "penalty" in inspect.signature(LogisticRegression).parameters else True
    kind = dict(l1_ratio=1) if new else dict(penalty="l1")
    return LogisticRegression(solver="liblinear", C=C, class_weight="balanced", max_iter=2000,
                              random_state=42, **kind)      # liblinear is stochastic without a seed


def nested_cv(D, repeats=20):
    X, y, total, grid = D[FEATURES].values.astype(float), D.y.values, np.zeros(len(D)), np.logspace(-3, 1, 12)
    for r in range(repeats):
        for tr, te in StratifiedKFold(5, shuffle=True, random_state=42 + r).split(X, y):
            keep = prune(X[tr], y[tr])
            sc = StandardScaler().fit(X[tr][:, keep])
            A, B, yt = sc.transform(X[tr][:, keep]), sc.transform(X[te][:, keep]), y[tr]
            inner = [(a, b, StandardScaler().fit(A[a])) for a, b in
                     StratifiedKFold(5, shuffle=True, random_state=42).split(A, yt)]
            ap = [np.mean([average_precision_score(yt[b], l1_model(C).fit(z.transform(A[a]), yt[a])
                                                   .predict_proba(z.transform(A[b]))[:, 1]) for a, b, z in inner])
                  for C in grid]
            total[te] += l1_model(grid[int(np.argmax(ap))]).fit(A, yt).predict_proba(B)[:, 1]
    return total / repeats


rows, adjusted = [], []
for name, cut in SUBSETS:
    D = P[P.interval <= cut]
    y = D.y.values
    for source, s in (("published out-of-fold predictions", D.p_mean.values), ("refitted nested cross-validation", nested_cv(D))):
        for metric, f in (("AUROC", roc_auc_score), ("AUPRC", average_precision_score)):
            lo, hi = boot_ci(y, s, f)
            rows.append(dict(subset=name, n=len(D), positive=y.sum(), predictions=source, metric=metric, estimate=f(y, s), lo=lo, hi=hi))
    for tag, E, base in (("all", D, ["gg"]), ("all", D, ["gg", "log_volume", "sharp"]),
                         ("pure-solid", D[D.gg == 0], ["log_volume", "sharp"])):
        adjusted.append(dict(interval=name, tumours=tag, **lrt(E, base, "JA")))
R = pd.DataFrame(rows)
R.to_csv(f"{OUT}/interval_sensitivity.csv", index=False)
print(R.round(3).to_string())
R = pd.DataFrame(adjusted)
R.to_csv(f"{OUT}/interval_sensitivity_adjusted.csv", index=False)
print(R.round(4).to_string())
