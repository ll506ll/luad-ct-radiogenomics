"""
external_classification.py
External classification of proliferation-high versus TRU with imputed labels (Table S9).

Input  : Grossmann et al. 2017 source data (DATA_ROOT/Grossmann2017);
         results/additional/external_subtypes_<cohort>.csv (from infer_subtypes.R)
Output : results/additional/external_classification.csv
Run    : python code/additional/external_classification.py
Notes  : the direction is fixed (higher density = proliferation-high). 95% CI: 2000 stratified bootstrap resamples,
         seed 42. Prespecified criterion: lower limit for JointAverage above 0.5 in the Moffitt cohort.
"""
import numpy as np
import pandas as pd

from _common import OUT, auroc, lrt
from _grossmann import FILES, LIKELY_SOLID_HU, load

LOCKED_MEAN = 32.44     # JointAverage at a locked density score of 0
D = {}
for cohort in FILES:
    s = pd.read_csv(f"{OUT}/external_subtypes_{cohort}.csv", dtype={"id": str}).set_index("id")
    D[cohort] = s.join(load(cohort)[0], validate="1:1")

rows, boots = [], {}


def bootstrap(y, x, n_boot=2000):
    rng = np.random.default_rng(42)
    a, b = np.where(y == 1)[0], np.where(y == 0)[0]
    out = []
    for _ in range(n_boot):
        k = np.r_[rng.choice(a, len(a)), rng.choice(b, len(b))]
        out.append(auroc(y[k], x[k]))
    return np.array(out)


def run(name, cohort, m, label="state"):
    q = m[m[label].notna()].copy()
    q["y"] = (q[label] == "DepHigh").astype(int)
    y = q.y.values
    for f in ("JA", "Mean", "Median", "log_volume"):
        x = q[f].values
        b = bootstrap(y, x)
        boots[name, cohort, f] = auroc(y, x), b, y.sum() * (len(y) - y.sum())
        r = dict(analysis=name, cohort=cohort, n_high=y.sum(), n_TRU=len(y) - y.sum(), feature=f, AUROC=auroc(y, x),
                 lo=np.percentile(b, 2.5), hi=np.percentile(b, 97.5))
        if f != "log_volume":
            t = lrt(q, ["log_volume"], f, interval="wald")
            r.update(OR_adj_volume=t["OR"], OR_lo=t["lo"], OR_hi=t["hi"], LRT_p=t["p"])
        rows.append(r)


for cohort, m in D.items():
    run("primary labels", cohort, m)
    run("median-centred labels", cohort, m, "state_centred")
    run("labels agree", cohort, m[m.state == m.state_centred])
    q = m[m.state.notna()]
    run("high-margin labels", cohort, q[q.margin >= q.margin.median()])
    run("likely solid", cohort, m[m.Median >= LIKELY_SOLID_HU])
    run("double offset excluded", cohort, m[~m.double_offset])

# ---- combined estimates, weighted by the number of proliferation-high/TRU pairs ----
for name in ("primary labels", "median-centred labels", "likely solid"):
    for f in ("JA", "Mean", "Median", "log_volume"):
        a1, b1, w1 = boots[name, "Moffitt", f]
        a2, b2, w2 = boots[name, "MAASTRO", f]
        b2 = np.random.default_rng(7).permutation(b2)      # decouple the two cohorts' draws
        b = (w1 * b1 + w2 * b2) / (w1 + w2)
        rows.append(dict(analysis=name, cohort="combined", feature=f, AUROC=(w1 * a1 + w2 * a2) / (w1 + w2),
                         lo=np.percentile(b, 2.5), hi=np.percentile(b, 97.5)))
R = pd.DataFrame(rows)
R.to_csv(f"{OUT}/external_classification.csv", index=False)
print(R.round(3).to_string())

for cohort, m in D.items():
    q = m[m.state.notna()]
    high, positive = q.state == "DepHigh", q.JA >= LOCKED_MEAN
    print(f"{cohort}, locked threshold: sensitivity {positive[high].mean():.2f}, specificity {(~positive[~high]).mean():.2f}")
