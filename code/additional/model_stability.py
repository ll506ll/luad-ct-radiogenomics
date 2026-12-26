"""
model_stability.py
Stability of the nested cross-validation and of the locked feature, subgroup performance, and calibration intervals
(Supplementary Methods S3 and S6).

1. Reruns the nested cross-validation of 03b with a seeded solver and records the features kept in each of the
   100 outer folds and the AUROC and AUPRC of each repeat.
2. Repeats redundancy pruning, standardisation, and the L1 fit at the locked penalty in 500 stratified bootstrap samples.
3. Evaluates the published out-of-fold predictions by site and within subgroups, without refitting.
4. Computes Wald and percentile-bootstrap confidence intervals for the calibration slope and calibration-in-the-large,
   and bootstrap intervals for the Brier score.

Input  : as for kernel_ggo_adjustment.py, plus results/nestedCV_oof_mean_per_patient.csv, calibrated_oof_per_patient.csv,
         RIDER_stable_features.txt
Output : results/additional/nested_cv_repeats.csv, nested_cv_selected_features.csv, locked_feature_bootstrap.csv,
         subgroup_auroc.csv, calibration_intervals.csv
Deps   : scikit-learn
Run    : python code/additional/model_stability.py   (several minutes)
Notes  : post hoc; seed 42.
"""
import inspect
import warnings
from collections import Counter

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler

from _common import JA, OUT, RESULTS, load_imaging_cohort, primary

warnings.filterwarnings("ignore")
LOCKED_C = 0.09027251779484578      # results/signature_locked_v2.json
P = primary(load_imaging_cohort())
FEATURES = [x.strip() for x in open(f"{RESULTS}/RIDER_stable_features.txt", encoding="utf-8-sig") if x.strip()]
X, y = P[FEATURES].values.astype(float), P.y.values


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
    args = inspect.signature(LogisticRegression).parameters
    kind = dict(penalty="l1") if "penalty" in args and args["penalty"].default != "deprecated" else dict(l1_ratio=1)
    return LogisticRegression(solver="liblinear", C=C, class_weight="balanced", max_iter=2000, random_state=42, **kind)


def kept(model, columns):
    return [FEATURES[columns[i]] for i in np.where(np.abs(model.coef_[0]) > 1e-8)[0]]


def stratified_sample(rng, y):
    a, b = np.where(y == 1)[0], np.where(y == 0)[0]
    return np.r_[rng.choice(a, len(a)), rng.choice(b, len(b))]


# ---- 1: nested cross-validation, features kept and performance of each repeat ----
repeats, folds, total, grid = [], [], np.zeros(len(y)), np.logspace(-3, 1, 12)
for r in range(20):
    oof = np.zeros(len(y))
    for f, (tr, te) in enumerate(StratifiedKFold(5, shuffle=True, random_state=42 + r).split(X, y)):
        columns = prune(X[tr], y[tr])
        sc = StandardScaler().fit(X[tr][:, columns])
        A, B, yt = sc.transform(X[tr][:, columns]), sc.transform(X[te][:, columns]), y[tr]
        inner = [(a, b, StandardScaler().fit(A[a])) for a, b in
                 StratifiedKFold(5, shuffle=True, random_state=42).split(A, yt)]
        ap = [np.mean([average_precision_score(yt[b], l1_model(C).fit(z.transform(A[a]), yt[a])
                                               .predict_proba(z.transform(A[b]))[:, 1]) for a, b, z in inner])
              for C in grid]
        model = l1_model(grid[int(np.argmax(ap))]).fit(A, yt)
        oof[te] = model.predict_proba(B)[:, 1]
        k = kept(model, columns)
        folds.append(dict(repeat=r + 1, fold=f + 1, C=grid[int(np.argmax(ap))], n_features=len(k), features=";".join(k)))
    repeats.append(dict(repeat=r + 1, AUROC=roc_auc_score(y, oof), AUPRC=average_precision_score(y, oof)))
    total += oof
R, F = pd.DataFrame(repeats), pd.DataFrame(folds)
R.to_csv(f"{OUT}/nested_cv_repeats.csv", index=False)
F.to_csv(f"{OUT}/nested_cv_selected_features.csv", index=False)
print(f"AUROC of the predictions averaged over repeats: {roc_auc_score(y, total / 20):.4f}")
print(f"AUROC of single repeats: mean {R.AUROC.mean():.4f}, SD {R.AUROC.std(ddof=1):.4f}, "
      f"range {R.AUROC.min():.3f}-{R.AUROC.max():.3f}; AUPRC mean {R.AUPRC.mean():.4f}, SD {R.AUPRC.std(ddof=1):.4f}")
print(f"Outer-fold models: {len(F)}; one feature {(F.n_features == 1).sum()}; JointAverage alone {(F.features == JA).sum()}; "
      f"containing JointAverage {F.features.str.split(';').map(lambda k: JA in k).sum()}; "
      f"no feature {(F.n_features == 0).sum()}; median {F.n_features.median():.0f} "
      f"(range {F.n_features.min()}-{F.n_features.max()})")

# ---- 2: stability of the locked feature ----
rng, B, rows = np.random.default_rng(42), 500, []
for b in range(B):
    i = stratified_sample(rng, y)
    columns = prune(X[i], y[i])
    k = kept(l1_model(LOCKED_C).fit(StandardScaler().fit_transform(X[i][:, columns]), y[i]), columns)
    rows.append(k)
n = Counter(f for k in rows for f in k)
S = pd.DataFrame([dict(feature=f, selected=c, proportion=c / B, selected_alone=sum(k == [f] for k in rows)) for f, c in n.most_common()])
S.to_csv(f"{OUT}/locked_feature_bootstrap.csv", index=False)
print(S.head(8).to_string())
print("Number of features in the bootstrap samples:", sorted(Counter(map(len, rows)).items()))

# ---- 3: sites and subgroups, published out-of-fold predictions ----
oof = pd.read_csv(f"{RESULTS}/nestedCV_oof_mean_per_patient.csv", encoding="utf-8-sig").set_index("PatientID")
P["p_mean"] = P.PatientID.map(oof.p_mean)
rows = []
for name, D in (("all", P), ("Stanford", P[P.site == "Stanford"]), ("VA", P[P.site == "VA"]), ("pure-solid (0% ground-glass)", P[P.gg == 0]),
                ("any ground-glass", P[P.gg > 0]), ("men", P[P.male == 1]), ("women", P[P.male == 0])):
    t, s, row = D.y.values, D.p_mean.values, dict(subset=name, n=len(D), positive=D.y.sum())
    if t.sum() >= 5:                 # too few positive tumours otherwise
        rng = np.random.default_rng(42)
        v = [roc_auc_score(t[i], s[i]) for i in (stratified_sample(rng, t) for _ in range(2000))]
        row.update(AUROC=roc_auc_score(t, s), lo=np.percentile(v, 2.5), hi=np.percentile(v, 97.5))
    rows.append(row)
G = pd.DataFrame(rows)
G.to_csv(f"{OUT}/subgroup_auroc.csv", index=False)
print(G.round(3).to_string())


# ---- 4: calibration ----
def logistic(lp, y, slope=True):
    """Newton-Raphson logistic recalibration: intercept and slope, or intercept alone with the slope fixed at 1."""
    Z, offset = (np.c_[np.ones(len(y)), lp], 0) if slope else (np.ones((len(y), 1)), lp)
    b = np.zeros(Z.shape[1])
    for _ in range(100):
        q = 1 / (1 + np.exp(-(Z @ b + offset)))
        step = np.linalg.solve(Z.T @ (Z * (q * (1 - q))[:, None]), Z.T @ (y - q))
        b += step
        if abs(step).max() < 1e-10:
            break
    return b, 1.96 * np.sqrt(np.diag(np.linalg.inv(Z.T @ (Z * (q * (1 - q))[:, None]))))


cal = pd.read_csv(f"{RESULTS}/calibrated_oof_per_patient.csv", encoding="utf-8-sig")
t, p = cal.y.values, cal.p_cal_oof.values
lp = np.log(p / (1 - p))


def calibration(i):
    return logistic(lp[i], t[i])[0][1], logistic(lp[i], t[i], slope=False)[0][0], np.mean((p[i] - t[i]) ** 2)


rng = np.random.default_rng(42)
v = np.array([calibration(rng.integers(0, len(t), len(t))) for _ in range(2000)])   # unstratified: the event rate may vary
estimate = np.array(calibration(np.arange(len(t))))
wald = np.array([logistic(lp, t)[1][1], logistic(lp, t, slope=False)[1][0], np.nan])
K = pd.DataFrame(dict(measure=["slope", "calibration-in-the-large", "Brier score"], estimate=estimate,
                      wald_lo=estimate - wald, wald_hi=estimate + wald,
                      bootstrap_lo=np.percentile(v, 2.5, axis=0), bootstrap_hi=np.percentile(v, 97.5, axis=0)))
K.to_csv(f"{OUT}/calibration_intervals.csv", index=False)
print(K.round(3).to_string())
