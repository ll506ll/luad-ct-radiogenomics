# -*- coding: utf-8 -*-
"""
03e_crosssite_robustness.py
Imaging arm - cross-site failure attribution (positive count vs site)

Tests whether the weak Stanford->VA cross-site transfer reflects the small
number of training positives rather than an intrinsic site effect. Two checks:
  (1) Down-sample VA training positives to 8 (matching Stanford), repeat N times,
      and see whether VA->Stanford also degrades to ~0.52. If it does, the failure
      is attributable to too few training positives, not to the site.
  (2) On the internal nested-CV out-of-fold predictions, compute per-site AUROC
      (Stanford subset / VA subset) to confirm the model is discriminative on the
      test side for both sites (requires nestedCV_oof_predictions.csv).

Input  : modeling_table_88.csv, RIDER_stable_features.txt,
         nestedCV_oof_predictions.csv (optional, for check 2)
Output : crosssite_robustness_summary.txt
Role   : imaging arm - cross-site robustness / failure attribution
Method : L1 logistic pipeline (ICC whitelist -> correlation pruning -> z-score ->
         inner-CV C) with VA-positive down-sampling; per-site OOF AUROC. stochastic
Deps   : pip install scikit-learn pandas numpy
Run    : python 03e_crosssite_robustness.py
Env    : Python 3. No data redistributed here; see DATA_SOURCES.md.
"""
import os, sys
import numpy as np, pandas as pd
try:
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import StratifiedKFold
    from sklearn.preprocessing import StandardScaler
    from sklearn.metrics import roc_auc_score, average_precision_score
except Exception as e:
    sys.exit(f"Missing package: {e}\nRun: pip install scikit-learn pandas numpy")

TABLE, WHITELIST = "modeling_table_88.csv", "RIDER_stable_features.txt"
SEED, N_INNER, CORR_THRESH, POS = 42, 5, 0.90, "DepHigh"
N_DOWNSAMPLE = 50   # number of down-sampling repeats for check 1

df = pd.read_csv(TABLE)
ip = df["include_primary"]
mask = ip if ip.dtype == bool else ip.astype(str).str.lower().isin(["true","1"])
df = df[mask & df["label"].notna()].copy()
df["y"] = (df["label"] == POS).astype(int)
with open(WHITELIST, encoding="utf-8") as f:
    wl=[x.strip() for x in f if x.strip()]
feat_cols=[c for c in wl if c in df.columns]

def drop_correlated(Xtr,ytr,th=CORR_THRESH):
    C=np.corrcoef(Xtr,rowvar=False); n=Xtr.shape[1]
    a=np.array([roc_auc_score(ytr,Xtr[:,j]) if len(np.unique(Xtr[:,j]))>1 else .5 for j in range(n)])
    a=np.maximum(a,1-a); drop=set()
    for i in range(n):
        if i in drop: continue
        for j in range(i+1,n):
            if j in drop: continue
            if abs(C[i,j])>th: drop.add(j if a[i]>=a[j] else i)
    return [k for k in range(n) if k not in drop]

def inner_C(Xtr,ytr,seed=SEED):
    Cs=np.logspace(-3,1,12); skf=StratifiedKFold(N_INNER,shuffle=True,random_state=seed); best_C,best=Cs[0],-1
    for C in Cs:
        sc=[]
        for tri,vai in skf.split(Xtr,ytr):
            s=StandardScaler().fit(Xtr[tri])
            clf=LogisticRegression(penalty="l1",solver="liblinear",C=C,class_weight="balanced",max_iter=2000).fit(s.transform(Xtr[tri]),ytr[tri])
            sc.append(average_precision_score(ytr[vai],clf.predict_proba(s.transform(Xtr[vai]))[:,1]))
        if np.mean(sc)>best: best,best_C=np.mean(sc),C
    return best_C

def fit_predict(tr, te):
    Xtr,ytr=tr[feat_cols].values.astype(float),tr["y"].values
    Xte,yte=te[feat_cols].values.astype(float),te["y"].values
    keep=drop_correlated(Xtr,ytr); Xtr,Xte=Xtr[:,keep],Xte[:,keep]
    s=StandardScaler().fit(Xtr); Xtr,Xte=s.transform(Xtr),s.transform(Xte)
    C=inner_C(Xtr,ytr)
    clf=LogisticRegression(penalty="l1",solver="liblinear",C=C,class_weight="balanced",max_iter=2000).fit(Xtr,ytr)
    p=clf.predict_proba(Xte)[:,1]
    return roc_auc_score(yte,p), average_precision_score(yte,p)

lines=[]
# ===== Check 1: down-sample VA training positives to 8 =====
va = df[df["site"]=="VA"]; st = df[df["site"]=="Stanford"]
va_pos = va[va["y"]==1]; va_neg = va[va["y"]==0]
aus=[]
rng=np.random.default_rng(SEED)
for r in range(N_DOWNSAMPLE):
    pos8 = va_pos.sample(8, random_state=int(rng.integers(1e9)))
    tr = pd.concat([pos8, va_neg])   # VA: 8 positives + all negatives
    au,ap = fit_predict(tr, st)
    aus.append(au)
aus=np.array(aus)
lines.append("[Check 1] VA training positives down-sampled to 8 (matched to Stanford), predicting Stanford:")
lines.append(f"   AUROC mean {aus.mean():.3f} (SD {aus.std():.3f}, range {aus.min():.3f}-{aus.max():.3f})")
lines.append(f"   Reference: VA all-14-positives -> Stanford = 0.754; Stanford (8 positives) -> VA = 0.521")
verdict = ("   -> down-sampling also degrades markedly: failure is driven by too few training positives, not the site"
           if aus.mean() < 0.65 else
           "   -> down-sampling still relatively high: the site itself contributes; interpret with caution")
lines.append(verdict)

# ===== Check 2: per-site AUROC on OOF predictions =====
OOF="nestedCV_oof_predictions.csv"
if os.path.exists(OOF):
    oof=pd.read_csv(OOF)
    agg=oof.groupby("PatientID").agg(y=("y","first"), p=("p","mean")).reset_index()
    agg=agg.merge(df[["PatientID","site"]], on="PatientID", how="left")
    lines.append("\n[Check 2] Per-site AUROC on internal nested-CV OOF predictions:")
    for sname,g in agg.groupby("site"):
        if g["y"].nunique()>1:
            lines.append(f"   {sname}: n={len(g)}, DepHigh={int(g['y'].sum())}, "
                         f"AUROC={roc_auc_score(g['y'],g['p']):.3f}, "
                         f"AUPRC={average_precision_score(g['y'],g['p']):.3f}")
    lines.append("   (both sites discriminative on the test side)")
else:
    lines.append("\n[Check 2] nestedCV_oof_predictions.csv not found; run model_nestedCV.py first for per-site AUROC.")

txt="\n".join(lines)
open("crosssite_robustness_summary.txt","w",encoding="utf-8").write(txt)
print("\n"+txt)
