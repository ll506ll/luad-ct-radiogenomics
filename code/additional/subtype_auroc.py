"""
subtype_auroc.py
Cross-tabulation and in-sample AUROCs under alternative molecular labels (Table S12).

Input  : results/modeling_table_88.csv; results/additional/subtype_centroid_96.csv (from subtype_centroid_crosscheck.R)
Output : results/additional/subtype_auroc.csv
Run    : python code/additional/subtype_auroc.py
Notes  : post hoc. Apparent (not cross-validated) AUROCs; 95% CI from 2000 bootstrap resamples, seed 42.
"""
import numpy as np
import pandas as pd

from _common import JA, OUT, RESULTS, auroc

m = pd.read_csv(f"{RESULTS}/modeling_table_88.csv", encoding="utf-8-sig")[["PatientID", "label", JA, "original_firstorder_Mean"]]
q = pd.read_csv(f"{OUT}/subtype_centroid_96.csv").merge(m, on="PatientID", validate="1:1")
assert (q.state.replace("S1/S2", np.nan).fillna("") == q.label.fillna("")).all()     # projector reproduces the study labels
print(pd.crosstab(q.state, q.centroid_subtype, margins=True))

rng = np.random.default_rng(42)
rows = []


def add(comparison, D, y):
    y = np.asarray(y).astype(int)
    for f, name in ((JA, "JointAverage"), ("original_firstorder_Mean", "mean attenuation")):
        x, b = D[f].values, []
        for _ in range(2000):
            i = rng.integers(0, len(y), len(y))
            if 0 < y[i].sum() < len(y):
                b.append(auroc(y[i], x[i]))
        rows.append(dict(comparison=comparison, n=len(y), positive=y.sum(), feature=name, AUROC=auroc(y, x),
                         lo=np.percentile(b, 2.5), hi=np.percentile(b, 97.5)))


s = q[q.state != "S1/S2"]
add("proliferation-high vs TRU, as in the main text", s, s.state == "DepHigh")
add("PP or PI vs TRU, nearest centroid", q, q.centroid_subtype != "TRU")
k = q[(q.state == "DepHigh") | ((q.state == "TRU") & (q.centroid_subtype == "TRU"))]
add("proliferation-high vs TRU by both methods", k, k.state == "DepHigh")
c = q[q.state_centred != "S1/S2"]
add("proliferation-high vs TRU, median-centred projector", c, c.state_centred == "DepHigh")
R = pd.DataFrame(rows)
R.to_csv(f"{OUT}/subtype_auroc.csv", index=False)
print(R.round(3).to_string())
