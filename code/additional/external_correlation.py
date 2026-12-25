"""
external_correlation.py
External examination of the density-proliferation correlation (Table S8, Supplementary Methods S7).

Input  : Grossmann et al. 2017 source data (DATA_ROOT/Grossmann2017); for part (e), the main imaging cohort
Output : results/additional/external_correlation.csv, plus a console summary
Run    : python code/additional/external_correlation.py
Notes  : primary test = JointAverage vs proliferation score, adjusted for volume, Moffitt cohort. Confidence
         intervals use the Fisher z transformation with a variance factor of 1.06^2. Seed 42 for the bootstrap.
"""
import numpy as np
import pandas as pd
from scipy import stats

from _common import OUT, load_imaging_cohort, partial_spearman
from _grossmann import FILES, LIKELY_SOLID_HU, load

GENES = {"MKI67": "4288", "TOP2A": "7153", "CCNB1": "891", "CDK1": "983", "PCNA": "5111", "E2F1": "1869"}

A = {}
for cohort in FILES:
    D, ex, cl = load(cohort)
    g = ex.loc[list(GENES.values())].T
    D["prolif"] = ((g - g.mean()) / g.std()).mean(axis=1)
    D["MKI67"] = g[GENES["MKI67"]]
    D["stage"] = cl["clinical.combined.stage.curated"].map({"I": 1, "II": 2, "III": 3}).fillna(4)
    A[cohort] = D


def ci(n, rho, k):
    z, se = np.arctanh(rho), 1.06 / np.sqrt(n - k - 3)
    return np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se)


rows = []


def add(cohort, subset, D, x, y, z):
    n, rho, p = partial_spearman(D, x, y, z)
    lo, hi = ci(n, rho, len(z))
    rows.append(dict(cohort=cohort, subset=subset, feature=x, endpoint=y, adjusted_for=" + ".join(z) or "none",
                     n=n, rho=rho, lo=lo, hi=hi, p=p))


for cohort, D in A.items():
    for subset, E in (("all", D), ("likely solid", D[D.Median >= LIKELY_SOLID_HU]), ("no double offset", D[~D.double_offset])):
        for x in ("JA", "Mean", "Median", "Min"):
            for y in ("prolif", "MKI67"):
                add(cohort, subset, E, x, y, [])
                add(cohort, subset, E, x, y, ["VOL"])
        if subset != "no double offset":
            for y in ("prolif", "MKI67"):
                for z in ("stage", "Mean", "Median"):
                    add(cohort, subset, E, "JA", y, ["VOL", z])
    add(cohort, "all", D, "Mean", "prolif", ["VOL", "JA"])
main = load_imaging_cohort()
for subset, D in (("all", main), ("pure-solid", main[main.gg == 0])):
    for x in ("JA", "Mean", "Median"):
        add("main imaging cohort", subset, D, x, "prolif_meta", ["VOL"])
R = pd.DataFrame(rows)
R.to_csv(f"{OUT}/external_correlation.csv", index=False)
print(R.round(4).to_string())

# ---- fixed-effect combination of the two cohorts (volume-adjusted) ----
for x in ("JA", "Mean"):
    q = R[(R.subset == "all") & (R.feature == x) & (R.endpoint == "prolif") & (R.adjusted_for == "VOL") & R.cohort.isin(FILES)]
    w = (q.n - 4) / 1.06 ** 2
    z, se = (w * np.arctanh(q.rho)).sum() / w.sum(), 1 / np.sqrt(w.sum())
    lo, hi = np.tanh([z - 1.96 * se, z + 1.96 * se])
    print(f"Combined, {x}: rho = {np.tanh(z):.3f} ({lo:.3f} to {hi:.3f}), p = {2 * stats.norm.sf(abs(z / se)):.3f}")

# ---- difference between mean attenuation and JointAverage (post hoc bootstrap) ----
for cohort, D in A.items():
    rng = np.random.default_rng(42)
    diff = []
    for _ in range(5000):
        B = D.iloc[rng.integers(0, len(D), len(D))]
        diff.append(partial_spearman(B, "Mean", "prolif", ["VOL"])[1] - partial_spearman(B, "JA", "prolif", ["VOL"])[1])
    print(cohort, "rho(Mean) - rho(JA), bootstrap 2.5 / 50 / 97.5%:", np.percentile(diff, [2.5, 50, 97.5]).round(3))
