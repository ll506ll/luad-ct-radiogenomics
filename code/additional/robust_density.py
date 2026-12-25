"""
robust_density.py
First-order alternatives to JointAverage (Section 3.3, Supplementary Methods S8).

Ranks mean, median, and 10th and 90th percentile attenuation by their dependence on the reconstruction kernel,
without using the molecular labels, then tests each in the same adjusted models as JointAverage. Compares simple
models by five-fold cross-validation repeated 20 times, without feature selection.

Input  : as for kernel_ggo_adjustment.py
Output : results/additional/robust_density_kernel_dependence.csv, robust_density_lrt.csv, robust_density_cv.csv
Run    : python code/additional/robust_density.py
Notes  : exploratory; seed 42.
"""
import numpy as np
import pandas as pd

from _common import OUT, auroc, fit_logistic, load_imaging_cohort, lrt, partial_spearman, primary

d = load_imaging_cohort()
P = primary(d)
S = P[P.gg == 0]
FAM = ["fam_LUNG", "fam_BONE", "fam_other"]        # four kernel families, STANDARD as reference
CANDIDATES = ["Mean", "Median", "P10", "P90"]

# ---- step 1: kernel dependence, adjusted for volume and ground-glass category (labels not used) ----
K = pd.DataFrame([dict(feature=f, **dict(zip(("n", "rho_with_sharp_kernel", "p"), partial_spearman(d, f, "sharp", ["VOL", "gg"]))))
                  for f in CANDIDATES + ["JA", "Min"]])
K.to_csv(f"{OUT}/robust_density_kernel_dependence.csv", index=False)
print(K.round(4).to_string())
print("Least kernel-dependent candidate:", min(CANDIDATES, key=lambda f: abs(K.set_index("feature").rho_with_sharp_kernel[f])))

# ---- step 2: adjusted likelihood-ratio tests and correlation with proliferation ----
R = pd.DataFrame([dict(subset=n, **lrt(D, base, f)) for f in CANDIDATES + ["JA"]
                  for n, D, base in (("all", P, ["gg", "log_volume", "sharp"]), ("pure-solid", S, ["log_volume", "sharp"]),
                                     ("all", P, ["gg", "log_volume"] + FAM), ("pure-solid", S, ["log_volume"] + FAM),
                                     ("all", P, ["sharp"]), ("all", P, ["gg"]))])
R.to_csv(f"{OUT}/robust_density_lrt.csv", index=False)
print(R.round(4).to_string())
for f in CANDIDATES + ["JA"]:
    n, rho, p = partial_spearman(d, f, "prolif_meta", ["VOL", "gg", "sharp"])
    print(f"{f} vs proliferation, adjusted for volume, ground-glass, kernel: rho = {rho:.3f}, p = {p:.3f}")


# ---- step 3: repeated cross-validation of simple models ----
def repeated_cv(cols, repeats=20, folds=5):
    rng = np.random.default_rng(42)
    y, X, out = P.y.values, P[cols].astype(float).values, []
    for _ in range(repeats):
        fold = np.empty(len(y), int)
        for c in (0, 1):
            i = rng.permutation(np.where(y == c)[0])
            fold[i] = np.arange(len(i)) % folds
        score = np.empty(len(y))
        for k in range(folds):
            tr = fold != k
            D = pd.DataFrame(X[tr], columns=cols).assign(y=y[tr])
            b = fit_logistic(D, cols)[1]
            score[~tr] = b[0] + ((X[~tr] - X[tr].mean(0)) / X[tr].std(0, ddof=1)) @ b[1:]
        out.append(auroc(y, score))
    return dict(model=" + ".join(cols), mean_AUROC=np.mean(out), sd_over_repeats=np.std(out, ddof=1))


R = pd.DataFrame([repeated_cv(c) for c in (["JA"], ["Mean"], ["Median"], ["gg"], ["sharp"], ["gg", "sharp"],
                                           ["gg", "sharp", "Mean"], ["gg", "sharp", "JA"])])
R.to_csv(f"{OUT}/robust_density_cv.csv", index=False)
print(R.round(3).to_string())
