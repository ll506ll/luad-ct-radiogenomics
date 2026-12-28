"""
same_fold_comparison.py
Comparison of the full modelling procedure with simple models in the same outer folds (Section 3.2, Table S13).

Reruns the nested cross-validation of 03b with a seeded solver, and five-fold cross-validation of prespecified simple
logistic models, in the same 20 x 5 outer folds. The main measure is the AUROC of the predictions averaged over repeats,
as for the main result; the mean AUROC of single repeats is reported beside it.

Pairs of a case and a control with identical predictors count as ties. Without this rule the averaged AUROC of
ground-glass category plus kernel is biased downwards: 279 of its 1364 pairs have identical predictors, and a patient's
own label is missing from the model that predicts that patient, so in such pairs the case nearly always gets the slightly
lower averaged prediction. Averaging makes this small difference consistent. The other models have no identical pairs.

The nested procedure is also run with a stricter pruning rule. In the published rule (drop_correlated in 03b-03d),
a feature that has just been dropped is still compared with the remaining features and can remove some of them; the
strict rule stops at that point. The script also reports whether the strict rule changes the locked feature set.

Input  : as for kernel_ggo_adjustment.py, plus results/RIDER_stable_features.txt
Output : results/additional/same_fold_comparison.csv, same_fold_differences.csv,
         same_fold_repeats.csv
Deps   : scikit-learn
Run    : python code/additional/same_fold_comparison.py   (several minutes)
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

from _common import OUT, RESULTS, load_imaging_cohort, primary

warnings.filterwarnings("ignore")
LOCKED_C = 0.09027251779484578      # results/signature_locked_v2.json
P = primary(load_imaging_cohort())
FEATURES = [x.strip() for x in open(f"{RESULTS}/RIDER_stable_features.txt", encoding="utf-8-sig") if x.strip()]
X, y, GRID = P[FEATURES].values.astype(float), P.y.values, np.logspace(-3, 1, 12)
FOLDS = [list(StratifiedKFold(5, shuffle=True, random_state=42 + r).split(X, y)) for r in range(20)]


def prune(X, y, strict, threshold=0.9):
    """Drop the feature with the lower univariate AUROC from each pair with |Pearson r| above the threshold."""
    C = np.abs(np.corrcoef(X, rowvar=False))
    a = np.array([roc_auc_score(y, X[:, j]) for j in range(X.shape[1])])
    a, drop = np.maximum(a, 1 - a), set()
    for i in range(X.shape[1]):
        if i in drop:
            continue
        for j in range(i + 1, X.shape[1]):
            if j in drop or C[i, j] <= threshold:
                continue
            if a[i] >= a[j]:
                drop.add(j)
            else:
                drop.add(i)
                if strict:
                    break
    return [k for k in range(X.shape[1]) if k not in drop]


def l1_model(C):
    # scikit-learn 1.8 replaced penalty="l1" by l1_ratio=1
    args = inspect.signature(LogisticRegression).parameters
    kind = dict(penalty="l1") if "penalty" in args and args["penalty"].default != "deprecated" else dict(l1_ratio=1)
    return LogisticRegression(solver="liblinear", C=C, class_weight="balanced", max_iter=2000, random_state=42, **kind)


def nested(strict):
    oof = np.zeros((20, len(y)))
    for r, folds in enumerate(FOLDS):
        for tr, te in folds:
            keep = prune(X[tr], y[tr], strict)
            sc = StandardScaler().fit(X[tr][:, keep])
            A, B, yt = sc.transform(X[tr][:, keep]), sc.transform(X[te][:, keep]), y[tr]
            inner = [(a, b, StandardScaler().fit(A[a])) for a, b in
                     StratifiedKFold(5, shuffle=True, random_state=42).split(A, yt)]
            ap = [np.mean([average_precision_score(yt[b], l1_model(C).fit(z.transform(A[a]), yt[a])
                                                   .predict_proba(z.transform(A[b]))[:, 1]) for a, b, z in inner])
                  for C in GRID]
            oof[r, te] = l1_model(GRID[int(np.argmax(ap))]).fit(A, yt).predict_proba(B)[:, 1]
    return oof


def simple(columns):
    Z, oof = P[columns].astype(float).values, np.zeros((20, len(y)))
    for r, folds in enumerate(FOLDS):
        for tr, te in folds:
            sc = StandardScaler().fit(Z[tr])
            oof[r, te] = (LogisticRegression(C=1e6, max_iter=5000).fit(sc.transform(Z[tr]), y[tr])
                          .predict_proba(sc.transform(Z[te]))[:, 1])
    return oof


models = {"full procedure": nested(False), "full procedure, strict pruning": nested(True),
          "ground-glass + kernel": simple(["gg", "sharp"]), "mean attenuation": simple(["Mean"]),
          "JointAverage (selected in the same patients)": simple(["JA"]),
          "ground-glass + kernel + mean attenuation": simple(["gg", "sharp", "Mean"]),
          "ground-glass + kernel + JointAverage": simple(["gg", "sharp", "JA"]),
          "ground-glass + kernel + mean attenuation + JointAverage": simple(["gg", "sharp", "Mean", "JA"])}
PREDICTORS = {"full procedure": FEATURES, "full procedure, strict pruning": FEATURES, "ground-glass + kernel": ["gg", "sharp"],
              "mean attenuation": ["Mean"], "JointAverage (selected in the same patients)": ["JA"],
              "ground-glass + kernel + mean attenuation": ["gg", "sharp", "Mean"],
              "ground-glass + kernel + JointAverage": ["gg", "sharp", "JA"],
              "ground-glass + kernel + mean attenuation + JointAverage": ["gg", "sharp", "Mean", "JA"]}
pos, neg = np.where(y == 1)[0], np.where(y == 0)[0]
identical = {m: (P[c].astype(float).values[pos][:, None] == P[c].astype(float).values[neg][None]).all(2) for m, c in PREDICTORS.items()}


def wins(p, same=None):
    """Case x control matrix: 1 if the case has the higher prediction, 0.5 for a tie, 0 otherwise. Its mean is the AUROC."""
    d = p[pos][:, None] - p[neg][None]
    w = (d > 0) + 0.5 * (d == 0)
    return w if same is None else np.where(same, 0.5, w)


rng = np.random.default_rng(42)
samples = [(rng.integers(len(pos), size=len(pos)), rng.integers(len(neg), size=len(neg))) for _ in range(2000)]
averaged = {m: wins(oof.mean(0), identical[m]) for m, oof in models.items()}
single = {m: np.mean([wins(p, identical[m]) for p in oof], axis=0) for m, oof in models.items()}


def resample(w):
    return np.array([w[np.ix_(a, b)].mean() for a, b in samples])


boot = {k: {m: resample(w) for m, w in W.items()} for k, W in (("averaged", averaged), ("single", single))}
rows, repeats = [], {}
for m, oof in models.items():
    repeats[m] = [wins(p, identical[m]).mean() for p in oof]
    lo, hi = np.percentile(boot["averaged"][m], [2.5, 97.5])
    rows.append(dict(model=m, averaged_predictions=averaged[m].mean(), lo=lo, hi=hi, mean_single_repeat=np.mean(repeats[m]),
                     sd_single_repeat=np.std(repeats[m], ddof=1), identical_pairs=identical[m].sum(),
                     averaged_without_tie_rule=wins(oof.mean(0)).mean(),
                     single_repeat_without_tie_rule=np.mean([wins(p).mean() for p in oof]),
                     distinct_predictions_repeat1=len(np.unique(oof[0].round(10))),
                     distinct_predictions_averaged=len(np.unique(oof.mean(0).round(10)))))
T = pd.DataFrame(rows)
T.to_csv(f"{OUT}/same_fold_comparison.csv", index=False)
pd.DataFrame(repeats).assign(repeat=range(1, 21)).to_csv(f"{OUT}/same_fold_repeats.csv", index=False)
print(T.round(3).T.to_string())

# ---- paired differences; patients resampled, folds and predictions fixed, so refitting is not covered ----
GK, GKM = "ground-glass + kernel", "ground-glass + kernel + mean attenuation"
PAIRS = [(m, "full procedure") for m in models if m != "full procedure"] + [
    (GKM, GK), ("ground-glass + kernel + JointAverage", GK), (GKM + " + JointAverage", GKM)]
rows = []
for a, b in PAIRS:
    r = dict(model=a, reference=b)
    for k, W in (("averaged", averaged), ("single", single)):
        lo, hi = np.percentile(boot[k][a] - boot[k][b], [2.5, 97.5])
        r.update({f"{k}_difference": W[a].mean() - W[b].mean(), f"{k}_lo": lo, f"{k}_hi": hi})
    rows.append(r)
D = pd.DataFrame(rows)
D.to_csv(f"{OUT}/same_fold_differences.csv", index=False)
print(D.round(3).to_string())

# ---- features kept at the locked penalty in all 84 patients, with each pruning rule ----
for strict in (False, True):
    keep = prune(X, y, strict)
    m = l1_model(LOCKED_C).fit(StandardScaler().fit_transform(X[:, keep]), y)
    print("strict" if strict else "published", "pruning:", len(keep), "features after pruning; kept by the locked model:",
          {FEATURES[keep[i]]: round(m.coef_[0][i], 3) for i in np.where(np.abs(m.coef_[0]) > 1e-8)[0]})
