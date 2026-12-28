# -*- coding: utf-8 -*-
"""
model_crosssite.py
========================================================================
Cross-site validation Stanford <-> VA (site hold-out, both directions).
Train on one site, test on the other. The pipeline is identical to
model_nestedCV.py but fit only on the TRAINING site (ICC whitelist ->
correlation pruning -> z-score -> inner-CV C selection), with the test
site used for prediction only. No ComBat (the site difference is exactly
what this analysis probes).

Input  : modeling_table_88.csv, RIDER_stable_features.txt
Output : crosssite_predictions.csv, crosssite_summary.txt  (-> Fig 2 cross-site)
Deps   : pip install scikit-learn pandas numpy
Run    : python model_crosssite.py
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
for f in (TABLE, WHITELIST):
    if not os.path.exists(f): sys.exit(f"File not found: {f}")

SEED, N_INNER, CORR_THRESH, POS = 42, 5, 0.90, "DepHigh"

df = pd.read_csv(TABLE)
ip = df["include_primary"]
mask = ip if ip.dtype == bool else ip.astype(str).str.lower().isin(["true","1"])
df = df[mask & df["label"].notna()].copy()
df["y"] = (df["label"] == POS).astype(int)
with open(WHITELIST, encoding="utf-8") as f:
    wl = [x.strip() for x in f if x.strip()]
feat_cols = [c for c in wl if c in df.columns]
print(f"main analysis {len(df)} cases; {len(feat_cols)} features")
print("site x label:")
print(pd.crosstab(df["site"], df["label"]))

def drop_correlated(Xtr, ytr, thresh=CORR_THRESH):
    """Note: a feature that has just been dropped is still compared with the features
    after it. Stopping there instead gives the same locked feature and an AUROC of
    0.736 instead of 0.742 (code/additional/same_fold_comparison.py)."""
    # within training fold: for each |r|>thresh pair, drop one (keep higher univariate AUC)
    C = np.corrcoef(Xtr, rowvar=False); n = Xtr.shape[1]
    aucs = np.array([roc_auc_score(ytr, Xtr[:,j]) if len(np.unique(Xtr[:,j]))>1 else .5
                     for j in range(n)]); aucs = np.maximum(aucs, 1-aucs)
    drop=set()
    for i in range(n):
        if i in drop: continue
        for j in range(i+1,n):
            if j in drop: continue
            if abs(C[i,j])>thresh: drop.add(j if aucs[i]>=aucs[j] else i)
    return [k for k in range(n) if k not in drop]

def inner_C(Xtr, ytr):
    # inner CV to select LASSO C (=1/lambda) by mean AUPRC
    Cs=np.logspace(-3,1,12); skf=StratifiedKFold(N_INNER,shuffle=True,random_state=SEED)
    best_C,best=Cs[0],-1
    for C in Cs:
        sc=[]
        for tri,vai in skf.split(Xtr,ytr):
            s=StandardScaler().fit(Xtr[tri])
            clf=LogisticRegression(penalty="l1",solver="liblinear",C=C,
                                   class_weight="balanced",max_iter=2000).fit(s.transform(Xtr[tri]),ytr[tri])
            sc.append(average_precision_score(ytr[vai],clf.predict_proba(s.transform(Xtr[vai]))[:,1]))
        if np.mean(sc)>best: best,best_C=np.mean(sc),C
    return best_C

def run(train_site, test_site):
    tr = df[df["site"]==train_site]; te = df[df["site"]==test_site]
    Xtr,ytr = tr[feat_cols].values.astype(float), tr["y"].values
    Xte,yte = te[feat_cols].values.astype(float), te["y"].values
    keep = drop_correlated(Xtr,ytr)
    Xtr,Xte = Xtr[:,keep], Xte[:,keep]
    s=StandardScaler().fit(Xtr); Xtr,Xte=s.transform(Xtr),s.transform(Xte)
    C=inner_C(Xtr,ytr)
    clf=LogisticRegression(penalty="l1",solver="liblinear",C=C,
                           class_weight="balanced",max_iter=2000).fit(Xtr,ytr)
    p=clf.predict_proba(Xte)[:,1]
    return yte,p,roc_auc_score(yte,p),average_precision_score(yte,p),len(tr),len(te),yte.mean()

rows=[]; out=[]
for a,b in [("Stanford","VA"),("VA","Stanford")]:
    yte,p,au,ap,ntr,nte,br = run(a,b)
    print(f"\n{a}->{b}: train {ntr}/test {nte}; AUROC={au:.3f} AUPRC={ap:.3f}(baseline {br:.3f})")
    rows.append({"train":a,"test":b,"n_train":ntr,"n_test":nte,
                 "AUROC":au,"AUPRC":ap,"base":br})
    for yi,pi in zip(yte,p): out.append({"dir":f"{a}->{b}","y":int(yi),"p":pi})

pd.DataFrame(out).to_csv("crosssite_predictions.csv",index=False,encoding="utf-8-sig")
res=pd.DataFrame(rows)
with open("crosssite_summary.txt","w",encoding="utf-8") as f:
    f.write("Cross-site validation Stanford<->VA (no ComBat; fit on train site, predict on test site)\n\n")
    f.write(res.round(3).to_string(index=False))
    f.write(f"\n\nmean bidirectional AUROC {res['AUROC'].mean():.3f}; cf. internal nested-CV (see model_nestedCV.py)")
print("\nWrote crosssite_predictions.csv / crosssite_summary.txt")
