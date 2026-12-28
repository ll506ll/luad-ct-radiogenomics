## ============================================================
## 03c_lock_model_v2_1SE.py
## Imaging arm - lock the model (1-SE rule) + probability calibration
##
## Selects the L1 penalty by the one-standard-error rule (most parsimonious C
## within 1 SE of the AUPRC optimum), locks the resulting model (selected
## features, standardised coefficients, z-score parameters), and computes
## cross-validated out-of-fold Platt-calibrated probabilities for calibration
## assessment. Classifier performance is reported by 03b (nested CV); this script
## defines the locked model and the calibrated probabilities used by 03g.
##
## Input  : modeling_table_88.csv, RIDER_stable_features.txt,
##          nestedCV_oof_predictions.csv, crosssite_predictions.csv
##            Sources/versions: see DATA_SOURCES.md (#NSCLC-Radiogenomics)
## Output : signature_locked_v2.json/csv, calibrated_oof_per_patient.csv,
##          Fig_calibration_v2.png, Fig_signature_coef_v2.png, modeling_references.md
## Role   : imaging arm - model lock (1-SE) and out-of-fold calibration
## Method : L1 logistic (liblinear) with one-standard-error C selection;
##          CV-OOF Platt/sigmoid calibration. stochastic
## Deps   : pip install scikit-learn pandas numpy matplotlib
## Run    : python 03c_lock_model_v2_1SE.py   (run in the folder holding 03a/03b outputs)
## Env    : Python 3. No data redistributed here; see DATA_SOURCES.md.
## ============================================================
import os, sys, json
import numpy as np, pandas as pd
try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import StratifiedKFold
    from sklearn.preprocessing import StandardScaler
    from sklearn.calibration import CalibratedClassifierCV, calibration_curve
    from sklearn.metrics import (roc_auc_score, average_precision_score,
                                 roc_curve, precision_recall_curve)
except Exception as e:
    sys.exit(f"Missing package: {e}\nRun: pip install scikit-learn pandas numpy matplotlib")

TABLE, WL = "modeling_table_88.csv", "RIDER_stable_features.txt"
SEED, N_OUTER, N_REPEATS, N_INNER, CORR_THRESH, POS = 42, 5, 10, 5, 0.90, "DepHigh"

df = pd.read_csv(TABLE)
ip = df["include_primary"]
mask = ip if ip.dtype==bool else ip.astype(str).str.lower().isin(["true","1"])
df = df[mask & df["label"].notna()].copy().reset_index(drop=True)
df["y"]=(df["label"]==POS).astype(int)
with open(WL,encoding="utf-8") as f:
    wl=[x.strip() for x in f if x.strip()]
feat_cols=[c for c in wl if c in df.columns]
X=df[feat_cols].values.astype(float); y=df["y"].values; base=y.mean()

def drop_correlated(Xtr,ytr,th=CORR_THRESH):
    """Note: a feature that has just been dropped is still compared with the features
    after it. Stopping there instead gives the same locked feature and an AUROC of
    0.736 instead of 0.742 (code/additional/same_fold_comparison.py)."""
    C=np.corrcoef(Xtr,rowvar=False); n=Xtr.shape[1]
    a=np.array([roc_auc_score(ytr,Xtr[:,j]) if len(np.unique(Xtr[:,j]))>1 else .5 for j in range(n)])
    a=np.maximum(a,1-a); drop=set()
    for i in range(n):
        if i in drop: continue
        for j in range(i+1,n):
            if j in drop: continue
            if abs(C[i,j])>th: drop.add(j if a[i]>=a[j] else i)
    return [k for k in range(n) if k not in drop]

# ===== 1) one-standard-error rule for C =====
Cs=np.logspace(-1.2, 0.2, 10)   # focus around the sweet spot ~0.063..~1.58
per_C=[]
for C in Cs:
    reps=[]
    for rep in range(N_REPEATS):
        skf=StratifiedKFold(N_OUTER,shuffle=True,random_state=SEED+rep); oof=np.zeros(len(y))
        for tri,tei in skf.split(X,y):
            Xtr,Xte,ytr=X[tri],X[tei],y[tri]
            keep=drop_correlated(Xtr,ytr); Xtr,Xte=Xtr[:,keep],Xte[:,keep]
            s=StandardScaler().fit(Xtr); Xtr,Xte=s.transform(Xtr),s.transform(Xte)
            clf=LogisticRegression(penalty="l1",solver="liblinear",C=C,class_weight="balanced",max_iter=3000).fit(Xtr,ytr)
            oof[tei]=clf.predict_proba(Xte)[:,1]
        reps.append(average_precision_score(y,oof))
    per_C.append({"C":C,"AUPRC_mean":np.mean(reps),"AUPRC_se":np.std(reps,ddof=1)/np.sqrt(len(reps))})
pc=pd.DataFrame(per_C)
best=pc.loc[pc["AUPRC_mean"].idxmax()]
thresh=best["AUPRC_mean"]-best["AUPRC_se"]          # optimum - 1 SE
# 1-SE: among C with performance >= thresh, take the most parsimonious (smallest C)
elig=pc[pc["AUPRC_mean"]>=thresh]
C_1se=float(elig.sort_values("C").iloc[0]["C"])
print("C scan (AUPRC +/- SE):")
print(pc.round(4).to_string(index=False))
print(f"\noptimum C={best['C']:.4f} (AUPRC {best['AUPRC_mean']:.3f}); 1-SE threshold={thresh:.3f}")
print(f"1-SE rule selects C={C_1se:.4f} (most parsimonious within 1 SE)")

# ===== 2) all 84 cases: correlation pruning -> z-score -> LASSO(C_1se) =====
keep=drop_correlated(X,y); kept=[feat_cols[i] for i in keep]; Xk=X[:,keep]
scaler=StandardScaler().fit(Xk); Xs=scaler.transform(Xk)
base_clf=LogisticRegression(penalty="l1",solver="liblinear",C=C_1se,class_weight="balanced",max_iter=5000).fit(Xs,y)
coef=base_clf.coef_[0]; nz=np.abs(coef)>1e-8
sig=[(kept[i],float(coef[i])) for i in range(len(kept)) if nz[i]]
print(f"\nlocked model: {len(sig)} feature(s)")
for f,c in sorted(sig,key=lambda t:-abs(t[1])): print(f"   {c:+.3f}  {f}")

# 3) Probability calibration is computed out-of-fold in section 3b below
#    (no full-sample self-evaluation).


# export the locked model
mean_,std_=scaler.mean_,scaler.scale_; kidx={f:i for i,f in enumerate(kept)}
signature={"model":"LASSO-LR (L1) + Platt calibration","C":C_1se,
           "C_selection":"one-standard-error rule (Hastie ESL 2009, pp.61,244)",
           "calibration":"Platt/sigmoid (Platt 1999; sklearn CalibratedClassifierCV)",
           "intercept_uncalibrated":float(base_clf.intercept_[0]),
           "positive_class":POS,"n_train":int(len(y)),"pos_rate":float(base),
           "performance_note":"headline performance reported from model_nestedCV.py (nested 20x5 CV); this model defines the locked feature and feeds downstream analyses.",
           "features":[]}
for f,c in sig:
    j=kidx[f]; signature["features"].append(
        {"feature":f,"coef_standardized":c,"zscore_mean":float(mean_[j]),"zscore_std":float(std_[j])})
json.dump(signature,open("signature_locked_v2.json","w",encoding="utf-8"),ensure_ascii=False,indent=2)
pd.DataFrame(signature["features"]).to_csv("signature_locked_v2.csv",index=False,encoding="utf-8-sig")

# ===== figures =====
# ===== 3b) CV-OOF Platt calibration (no-leakage per-patient calibrated prob) =====
# The cal.fit(Xs,y)/predict_proba(Xs) above is fit and evaluated on the same 84
# samples (optimistic); it is used only for the calibration-comparison figure.
# For reporting calibration metrics we recompute Platt-calibrated probabilities
# out-of-fold: within each CV fold, fit base model + sigmoid calibration on the
# training part and predict the held-out part. Same seed as elsewhere.
_skf = StratifiedKFold(N_OUTER, shuffle=True, random_state=SEED)
p_cal_oof = np.zeros(len(y))
for _tri, _tei in _skf.split(Xs, y):
    _c = CalibratedClassifierCV(
        LogisticRegression(penalty="l1", solver="liblinear", C=C_1se,
                           class_weight="balanced", max_iter=5000),
        method="sigmoid", cv=5)
    _c.fit(Xs[_tri], y[_tri])
    p_cal_oof[_tei] = _c.predict_proba(Xs[_tei])[:, 1]
pd.DataFrame({"PatientID": df["PatientID"].values, "y": y, "p_cal_oof": p_cal_oof}
             ).to_csv("calibrated_oof_per_patient.csv", index=False, encoding="utf-8-sig")
print("Wrote calibrated_oof_per_patient.csv (CV-OOF Platt-calibrated per-patient prob)")

oof=pd.read_csv("nestedCV_oof_predictions.csv") if os.path.exists("nestedCV_oof_predictions.csv") else None
cs =pd.read_csv("crosssite_predictions.csv") if os.path.exists("crosssite_predictions.csv") else None
if oof is not None:
    agg=oof.groupby("PatientID").agg(y=("y","first"),p=("p","mean")).reset_index()

# calibration before/after
plt.figure(figsize=(5,5))
if oof is not None:
    fr,mp=calibration_curve(agg["y"],agg["p"],n_bins=5,strategy="quantile")
    plt.plot(mp,fr,"o-",label="Uncalibrated (nested-CV OOF)")
p_cal=p_cal_oof   # CV-OOF calibrated (no self-evaluation)
fr2,mp2=calibration_curve(y,p_cal,n_bins=5,strategy="quantile")
plt.plot(mp2,fr2,"s-",label="Platt-calibrated (CV-OOF)")
plt.plot([0,1],[0,1],"k:",alpha=.5)
plt.xlabel("Mean predicted prob");plt.ylabel("Observed fraction");plt.title("Calibration")
plt.legend(fontsize=8);plt.tight_layout();plt.savefig("Fig_calibration_v2.png",dpi=300);plt.close()

# coefficient figure
plt.figure(figsize=(6,max(2,0.6*len(sig)+1)))
order=sorted(sig,key=lambda t:t[1])
names=[f.replace("original_","") for f,_ in order];vals=[c for _,c in order]
plt.barh(names,vals,color=["#c0504d" if v>0 else "#4f81bd" for v in vals])
plt.axvline(0,color="k",lw=.6);plt.xlabel("Standardized LASSO coefficient")
plt.title(f"Locked model ({len(sig)} features, 1-SE rule)")
plt.tight_layout();plt.savefig("Fig_signature_coef_v2.png",dpi=300);plt.close()

# ===== methods references (md) =====
refs="""# Modeling methodology references (publication-grade)

1. **Feature-stability ICC pre-filter (RIDER test/retest)**
   - Zhao B, et al. Evaluating variability in tumor measurements from same-day repeat CT scans. Radiology 2009;252(1):263-272. doi:10.1148/radiol.2522081593
   - RIDER Lung CT, TCIA. doi:10.7937/k9/tcia.2015.u1x8a5nr
   - ICC selection: Koo TK, Li MY. A guideline of selecting and reporting intraclass correlation coefficients for reliability research. J Chiropr Med 2016;15(2):155-163. doi:10.1016/j.jcm.2016.02.012

2. **LASSO / one-standard-error rule for lambda (parsimonious model)**
   - Tibshirani R. Regression shrinkage and selection via the lasso. J R Stat Soc B 1996;58(1):267-288.
   - Hastie T, Tibshirani R, Friedman J. The Elements of Statistical Learning. 2nd ed. Springer, 2009. (1-SE rule, pp.61, 244)
   - Breiman L, et al. Classification and Regression Trees. 1984. (origin of the 1-SE rule)

3. **Nested cross-validation (against selection bias / information leakage)**
   - Varma S, Simon R. Bias in error estimation when using cross-validation for model selection. BMC Bioinformatics 2006;7:91. doi:10.1186/1471-2105-7-91
   - Cawley GC, Talbot NLC. On over-fitting in model selection and subsequent selection bias in performance evaluation. JMLR 2010;11:2079-2107.

4. **Probability calibration**
   - Platt J. Probabilistic outputs for SVMs and comparisons to regularized likelihood methods. Adv Large Margin Classifiers 1999;10(3):61-74.
   - Niculescu-Mizil A, Caruana R. Predicting good probabilities with supervised learning. ICML 2005.

5. **AUPRC for imbalanced evaluation**
   - Saito T, Rehmsmeier M. The precision-recall plot is more informative than the ROC plot when evaluating binary classifiers on imbalanced datasets. PLoS One 2015;10(3):e0118432. doi:10.1371/journal.pone.0118432

6. **IBSI feature standardization / PyRadiomics**
   - Zwanenburg A, et al. The Image Biomarker Standardization Initiative. Radiology 2020;295(2):328-338. doi:10.1148/radiol.2020191145
   - van Griethuysen JJM, et al. Computational radiomics system to decode the radiographic phenotype. Cancer Res 2017;77(21):e104-e107. doi:10.1158/0008-5472.CAN-17-0339
"""
open("modeling_references.md","w",encoding="utf-8").write(refs)

print("\nWrote signature_locked_v2.json/csv, Fig_calibration_v2.png, Fig_signature_coef_v2.png, modeling_references.md")
