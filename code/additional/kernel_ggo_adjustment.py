"""
kernel_ggo_adjustment.py
Confounding analyses in the imaging cohort (Section 3.3, Supplementary Methods S8).

Tests whether JointAverage remains associated with the proliferation-high state after adjustment for ground-glass
category, log tumour volume, reconstruction kernel, sex, and contrast enhancement, and whether its correlation with
proliferation remains after the same adjustments. Also simulates the power of the fully adjusted tests.

Input  : results/modeling_table_88.csv, seg_referenced_ct_params.csv, imaging_proliferation_perTumor.csv;
         NSCLC-Radiogenomics clinical CSV (DATA_ROOT)
Output : results/additional/confounding_lrt.csv, imaging_proliferation_partial.csv, power_simulation.csv
Run    : python code/additional/kernel_ggo_adjustment.py
Notes  : in-sample, exploratory, not corrected for multiple testing. Odds ratios have profile-likelihood intervals.
         Seed 42 for the simulations.
"""
import numpy as np
import pandas as pd
from scipy import stats

from _common import OUT, fit_logistic, load_imaging_cohort, lrt, partial_spearman, primary

d = load_imaging_cohort()
P = primary(d)
S = P[P.gg == 0]                                   # pure-solid tumours

# ---- distribution of the potential confounders ----
print("Ground-glass present x state: Fisher p =", round(stats.fisher_exact(pd.crosstab(P.gg > 0, P.y))[1], 4))
print("Sharp kernel x state: Fisher p =", round(stats.fisher_exact(pd.crosstab(P.sharp, P.y))[1], 4))
print("Male x state: Fisher p =", round(stats.fisher_exact(pd.crosstab(P.male, P.y))[1], 4))
print("Intravenous contrast (-1 = unknown) x state:\n", pd.crosstab(P.contrast.fillna(-1), P.y))
print("JointAverage vs ground-glass category: Spearman rho =", round(stats.spearmanr(P.JA, P.gg)[0], 2))

# ---- likelihood-ratio tests ----
FAM = ["fam_LUNG", "fam_BONE", "fam_other"]
rows = []


def add(subset, D, base, feature="JA"):
    rows.append(dict(subset=subset, **lrt(D, base, feature)))


for f in ("JA", "Mean", "Min", "sharp"):
    for base in ([], ["gg"], ["sharp"], ["log_volume"], ["gg", "log_volume"], ["gg", "sharp"], ["log_volume", "sharp"],
                 ["gg", "log_volume", "sharp"]):
        if f not in base:
            add("all", P, base, f)
    for base in ([], ["log_volume"], ["sharp"], ["log_volume", "sharp"]):
        if f not in base:
            add("pure-solid", S, base, f)
add("all", P, ["male"])
add("all", P, ["gg", "male"])
# intravenous contrast: tumours with known status, and all tumours with unknown status as a separate level
K, SK, LEVELS = P[P.contrast.notna()], S[S.contrast.notna()], ["contrast_yes", "contrast_unknown"]
add("all, contrast known", K, ["contrast"])
add("all, contrast known", K, ["gg", "contrast"])
add("all, contrast known", K, ["gg", "log_volume", "sharp", "contrast"])
add("pure-solid, contrast known", SK, ["log_volume", "sharp", "contrast"])
add("all", P, ["gg"] + LEVELS)
add("all", P, ["gg", "log_volume", "sharp"] + LEVELS)
add("pure-solid", S, ["log_volume", "sharp"] + LEVELS)
# further adjustment for mean attenuation, and alternative kernel definitions
for k in (["sharp"], ["sharp_wide"], FAM):
    add("all", P, ["gg", "log_volume"] + k)
    add("all", P, ["gg", "Mean", "log_volume"] + k)
    add("pure-solid", S, k)
    add("pure-solid", S, ["log_volume"] + k)
    add("pure-solid", S, ["Mean", "log_volume"] + k)
    add("pure-solid", S, ["Mean", "log_volume"] + k, "Min")
GE = ["fam_LUNG", "fam_BONE"]
add("all, GE kernels", P[P.family != "other"], ["gg", "log_volume"] + GE)
add("pure-solid, GE kernels", S[S.family != "other"], ["log_volume"] + GE)
add("pure-solid, GE kernels", S[S.family != "other"], ["Mean", "log_volume"] + GE)
R = pd.DataFrame(rows).drop_duplicates()
R.to_csv(f"{OUT}/confounding_lrt.csv", index=False)
print(R.round(4).to_string())

# ---- correlation with proliferation ----
rows = []
for subset, D in (("all", d), ("labelled", P), ("pure-solid", d[d.gg == 0]), ("ground-glass present", d[d.gg > 0])):
    for y in ("prolif_meta", "MKI67_z"):
        for z in ([], ["VOL"], ["gg"], ["VOL", "gg"], ["VOL", "sharp"], ["VOL", "gg", "sharp"], ["VOL", "gg", "Mean"],
                  ["VOL", "Min"], ["VOL", "Mean"]):
            if subset == "pure-solid" and "gg" in z:
                continue
            n, rho, p = partial_spearman(D, "JA", y, z)
            rows.append(dict(subset=subset, endpoint=y, adjusted_for=" + ".join(z) or "none", n=n, rho=rho, p=p))
R = pd.DataFrame(rows)
R.to_csv(f"{OUT}/imaging_proliferation_partial.csv", index=False)
print(R.round(4).to_string())


# ---- power of the adjusted likelihood-ratio tests, covariates fixed at their observed values ----
def power(D, base, feature, odds_ratio, n_sim=1000):
    rng = np.random.default_rng(42)
    X = D[base + [feature]].astype(float)
    Z = ((X - X.mean()) / X.std()).values
    eta = Z @ np.r_[fit_logistic(D, base)[1][1:], np.log(odds_ratio)]
    lo, hi = -10, 10                               # intercept that keeps the observed prevalence
    for _ in range(60):
        mid = (lo + hi) / 2
        if (1 / (1 + np.exp(-(mid + eta)))).mean() < D.y.mean():
            lo = mid
        else:
            hi = mid
    pr = 1 / (1 + np.exp(-(mid + eta)))
    hit = fitted = 0
    for _ in range(n_sim):
        E = D[base + [feature]].copy()
        E["y"] = (rng.random(len(D)) < pr).astype(int)
        if not 3 <= E.y.sum() <= len(E) - 3:
            continue
        try:
            with np.errstate(all="ignore"):
                p = lrt(E, base, feature, interval="wald")["p"]
        except np.linalg.LinAlgError:
            continue
        if np.isfinite(p):
            fitted += 1
            hit += p < 0.05
    return hit / max(fitted, 1), fitted


rows = []
for f in ("JA", "Mean"):
    for subset, D, base in (("all", P, ["gg", "log_volume", "sharp"]), ("pure-solid", S, ["log_volume", "sharp"])):
        for o in (1.5, 2, 2.5, 3, 4, 5):
            pw, k = power(D, base, f, o)
            rows.append(dict(subset=subset, feature=f, odds_ratio=o, power=pw, simulations_fitted=k))
R = pd.DataFrame(rows)
R.to_csv(f"{OUT}/power_simulation.csv", index=False)
print(R.round(3).to_string())
