"""
label_sensitivity.py
Sensitivity of the imputed imaging-cohort labels to undetected genes and to assignment confidence
(Supplementary Methods S1, Tables 3 and S14).

Repeats the projection of 01b (ssGSEA, highest-scoring subtype) in Python and the main analyses with the resulting labels.
Three questions are kept apart:
  imputation      the same 18,828 genes (those detected in at least one of the 88 tumours), missing values replaced by the
                  matrix minimum, by the lowest detected value of the gene, or by the median of the gene. ssGSEA uses ranks
                  within a tumour, so any constant below the detected values gives the same scores as the minimum;
  gene filtering  genes detected in at least 50% or 80% of the tumours, matrix minimum for missing values;
  centring        gene-wise median centring (labels from subtype_centring_check.R).
The published labels used all 22,126 genes and the matrix minimum; the script checks that this setting reproduces them.
Also repeats the analyses without tumours whose two highest min-max-scaled scores differ by less than 0.10.

A new labelling changes both the labels and the tumours on the axis. AUROCs are therefore also given in the tumours that
both labellings place on the axis (pairwise common subset, with each set of labels) and in the tumours that every
labelling places on the axis (fixed subset). AUROCs are those of single features, without model fitting. The number of
marker genes detected per tumour is compared with the labels and the CT features.

Input  : as for kernel_ggo_adjustment.py; GSE103584 expression matrix and Roh et al. supplementary tables (DATA_ROOT);
         results/additional/subtype_labels_96.csv
Output : results/additional/label_sensitivity.csv, label_sensitivity_fixed_subset.csv, marker_detection.csv
Deps   : openpyxl
Run    : python code/additional/label_sensitivity.py
Notes  : post hoc. subtype_labels_96.csv (subtype_centring_check.R) supplies the published and median-centred labels.
"""
import glob
import os

import numpy as np
import pandas as pd
from scipy import stats

from _common import DATA_ROOT, OUT, auroc, load_imaging_cohort, lrt, primary

d = load_imaging_cohort()
ids = d.PatientID.tolist()
g = pd.read_csv(glob.glob(os.path.join(DATA_ROOT, "GSE103584", "GSE103584_R01_NSCLC_RNAseq.txt*"))[0], sep="\t", index_col=0)
t = pd.read_excel(glob.glob(os.path.join(DATA_ROOT, "Roh2022", "*.xlsx"))[0], sheet_name="Table S10").iloc[:, :2].dropna()
SETS = {k: set(v.iloc[:, 1]) for k, v in t.groupby(t.columns[0])}
published = pd.read_csv(f"{OUT}/subtype_labels_96.csv").set_index("PatientID").loc[ids]


def ssgsea(M, integer_ranks=True):
    """ssGSEA scores as in GSVA (alpha = 0.25), before normalisation; subtypes in rows. GSVA stores ranks as integers,
    which truncates the half ranks of ties; without this step the labels are the same (checked below)."""
    masks, n = {k: M.index.isin(v) for k, v in SETS.items()}, len(M)
    out = {}
    for s in M.columns:
        r = stats.rankdata(M[s].values, method="average")
        r = r.astype(int) if integer_ranks else r
        o = np.argsort(-r, kind="stable")
        w = r[o].astype(float) ** 0.25
        out[s] = {}
        for k, m in masks.items():
            hit = m[o]
            inside = np.cumsum(np.where(hit, w, 0))
            out[s][k] = (inside / inside[-1] - np.cumsum(~hit) / (n - hit.sum())).sum()
    return pd.DataFrame(out)


def assign(S):
    z = np.sort(((S - S.min()) / (S.max() - S.min())).values, axis=0)
    subtype = S.idxmax()
    return pd.DataFrame(dict(subtype=subtype, state=subtype.map({"S3": "DepHigh", "S4": "DepHigh", "S5": "TRU"}).fillna("S1/S2"),
                             margin=z[-1] - z[-2]))


missing = g[ids].isna()
print("Marker genes, proportion of values missing:", round(missing[g.index.isin(set().union(*SETS.values()))].values.mean(), 3),
      {k: round(missing[g.index.isin(v)].values.mean(), 3) for k, v in SETS.items()})
filled, detected = g.fillna(np.nanmin(g.values))[ids], g[ids].notna().mean(axis=1)
some = g[ids][detected > 0]                        # one gene universe for the imputation comparison
VARIANTS = {"minimum (published labels)": filled, "imputation: minimum": filled[detected > 0],
            "imputation: lowest detected value of the gene": some.T.fillna(some.min(axis=1)).T,
            "imputation: gene median": some.T.fillna(some.median(axis=1)).T,
            "gene filter: detected in >=50%": filled[detected >= 0.5], "gene filter: detected in >=80%": filled[detected >= 0.8]}
# restriction to genes detected in all tumours is not possible: no S4 marker gene would remain
print("Marker genes left:", {name: {k: int(M.index.isin(v).sum()) for k, v in SETS.items()} for name, M in VARIANTS.items()})
assert not (detected[detected.index.isin(SETS["S4"])] == 1).any()


def analyse(name, state, genes):
    """Whole-sample results with the variant's labels, and AUROCs in the tumours that both labellings place on the axis."""
    D = d.assign(state=state)
    D = D[D.state != "S1/S2"].assign(y=lambda e: (e.state == "DepHigh").astype(int))
    both = (state != "S1/S2") & (published.state.values != "S1/S2")
    c, new, old = d[both], (state[both] == "DepHigh").astype(int), (published.state.values[both] == "DepHigh").astype(int)
    row = dict(variant=name, genes=genes, n=len(D), positive=D.y.sum(), prevalence=D.y.mean(),
               high_to_TRU=int(((old == 1) & (new == 0)).sum()), TRU_to_high=int(((old == 0) & (new == 1)).sum()),
               left_axis=int(((state == "S1/S2") & (published.state.values != "S1/S2")).sum()),
               joined_axis=int(((state != "S1/S2") & (published.state.values == "S1/S2")).sum()),
               AUROC_JA=auroc(D.y, D.JA), AUROC_Mean=auroc(D.y, D.Mean),
               shared_n=int(both.sum()), shared_positive_published=old.sum(), shared_positive_variant=new.sum(),
               shared_AUROC_JA_published=auroc(old, c.JA), shared_AUROC_JA_variant=auroc(new, c.JA),
               shared_AUROC_Mean_published=auroc(old, c.Mean), shared_AUROC_Mean_variant=auroc(new, c.Mean))
    for tag, E, base in (("gg", D, ["gg"]), ("full", D, ["gg", "log_volume", "sharp"]), ("solid", D[D.gg == 0], ["log_volume", "sharp"])):
        if min(E.y.sum(), len(E) - E.y.sum()) < 10:          # too few tumours for the adjusted model
            continue
        k = lrt(E, base, "JA")
        row.update({f"{tag}_n": k["n"], f"{tag}_OR": k["OR"], f"{tag}_lo": k["lo"], f"{tag}_hi": k["hi"], f"{tag}_p": k["p"]})
    return row


rows, states = [], {}
for name, M in VARIANTS.items():
    L = assign(ssgsea(M))
    print(name, "- labels changed if ranks are not truncated:", (assign(ssgsea(M, False)).subtype.values != L.subtype.values).sum())
    if name.startswith("minimum"):
        assert (L.subtype.values == published.subtype.values).all(), "published labels not reproduced"
        margin = L.margin.values
    states[name] = L.state.values
    rows.append(analyse(name, L.state.values, len(M)))
states["median centring (Table S12)"] = published.state_centred.values
rows.append(analyse("median centring (Table S12)", published.state_centred.values, np.nan))
low = margin < 0.10
on_axis = published.state.values != "S1/S2"
print("Margin below 0.10:", (low & on_axis).sum(), "of", on_axis.sum(), "; proliferation-high:", (low & (published.state.values == "DepHigh")).sum())
rows.append(analyse("published labels, margin >=0.10", np.where(low, "S1/S2", published.state.values), len(filled)))

# tumours on the axis with every labelling
fixed = np.all([states[k] != "S1/S2" for k in states], axis=0)
F = pd.DataFrame([dict(variant=k, n=fixed.sum(), positive=(states[k][fixed] == "DepHigh").sum(),
                       **{f"AUROC_{f}": auroc((states[k][fixed] == "DepHigh").astype(int), d[f][fixed]) for f in ("JA", "Mean")}) for k in states])
F.to_csv(f"{OUT}/label_sensitivity_fixed_subset.csv", index=False)
print(F.round(3).to_string())
# detection rate of the marker genes per tumour, as a possible link between tissue quality, labels and CT
d["marker_detection"] = 1 - missing[g.index.isin(set().union(*SETS.values()))].mean().values
P = primary(d)
high, tru = P.marker_detection[P.y == 1], P.marker_detection[P.y == 0]
by_label = [dict(test="median", variable="DepHigh", estimate=high.median()), dict(test="median", variable="TRU", estimate=tru.median()),
            dict(test="Mann-Whitney", variable="DepHigh vs TRU", p=stats.mannwhitneyu(high, tru).pvalue)]
rows_d = [dict(test="Spearman", variable=f, estimate=stats.spearmanr(P.marker_detection, P[f])[0], p=stats.spearmanr(P.marker_detection, P[f])[1])
          for f in ("JA", "Mean", "gg")]
for base in (["gg"], ["gg", "log_volume", "sharp"]):
    k = lrt(P, base + ["marker_detection"], "JA")
    rows_d.append(dict(test="odds ratio of JA", variable="adjusted for " + k["adjusted_for"], estimate=k["OR"], lo=k["lo"], hi=k["hi"], p=k["p"]))
rows_d += by_label
pd.DataFrame(rows_d).to_csv(f"{OUT}/marker_detection.csv", index=False)
print(pd.DataFrame(rows_d).round(3).to_string())
T = pd.DataFrame(rows)
T.to_csv(f"{OUT}/label_sensitivity.csv", index=False)
print(T.round(3).T.to_string())
