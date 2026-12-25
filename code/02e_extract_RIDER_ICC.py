# -*- coding: utf-8 -*-
"""
extract_RIDER_ICC_2b.py   (suggested repo path: imaging/icc_prefilter.py)

RIDER step 2b: extract features on the test/retest pairs, compute per-feature
ICC, and write the stable-feature whitelist.

For the 26 paired subjects (test/retest, 1.25mm LUNG-kernel CT, matched SEG),
extract the same 107 PyRadiomics features as the main cohort, then for each
feature compute the test-vs-retest ICC. Both ICC(2,1) (absolute agreement) and
ICC(3,1) (consistency) are reported; features with ICC > 0.75 form the whitelist.

Settings (identical to the main-cohort extractor):
  resampledPixelSpacing=[1,1,1], interpolator='sitkBSpline', binWidth=25,
  normalize=False, label=1, geometryTolerance=0.001, correctMask=True,
  minimumROIDimensions=2, minimumROISize=8; enableAllFeatures() on Original -> 107.

Input  : RIDER_pairs_LUNG_final2.csv  (from build_RIDER_pairs_2a_final2.py; 26 subjects x 2 rows)
         + the CT series and DICOM-SEG referenced therein
Output : RIDER_features_testretest.csv  -> one row per (subject, role) with 107 features
         RIDER_ICC_results.csv          -> per-feature ICC2/ICC3 + 95% CI + >0.75 flag
         RIDER_stable_features.txt       -> whitelist of features with ICC(2,1) > 0.75
Role   : test-retest reproducibility prefilter. The whitelist is the ICC gate
         applied before LASSO in the imaging classifier (modeling behind Fig 2).

Dependencies: pip install pyradiomics pydicom-seg SimpleITK pingouin pandas numpy
              (pingouin computes ICC; pydicom-seg converts the SEG to a mask)
Run         : python extract_RIDER_ICC_2b.py
"""

import os, sys, glob
import numpy as np
import pandas as pd

try:
    import SimpleITK as sitk
    import pydicom
    import pydicom_seg
    from radiomics import featureextractor
    import pingouin as pg
    import logging
    logging.getLogger("radiomics").setLevel(logging.ERROR)
except Exception as e:
    sys.exit(f"Missing package: {e}\nInstall first: pip install pyradiomics pydicom-seg SimpleITK pingouin pandas numpy")

PAIRS = "RIDER_pairs_LUNG_final2.csv"
if not os.path.exists(PAIRS):
    sys.exit(f"{PAIRS} not found; run build_RIDER_pairs_2a_final2.py first")
pairs = pd.read_csv(PAIRS)
print(f"Pairs: {pairs['PatientID'].nunique()} subjects x test/retest, {len(pairs)} rows")

# ---- Extractor: same settings as the main cohort ----
settings = {
    "resampledPixelSpacing": [1, 1, 1],
    "interpolator": "sitkBSpline",
    "binWidth": 25,
    "normalize": False,
    "label": 1,
    "geometryTolerance": 0.001,
    "correctMask": True,
    "minimumROIDimensions": 2,
    "minimumROISize": 8,
}
extractor = featureextractor.RadiomicsFeatureExtractor(**settings)
extractor.disableAllImageTypes(); extractor.enableImageTypeByName("Original")
extractor.enableAllFeatures()   # Original image type + all feature classes = 107

def load_ct(ct_dir):
    """Read a CT series folder -> SimpleITK Image (ordered by ImagePositionPatient)."""
    reader = sitk.ImageSeriesReader()
    files = reader.GetGDCMSeriesFileNames(ct_dir)
    if not files:
        files = sorted(glob.glob(os.path.join(ct_dir, "*.dcm")))
    reader.SetFileNames(files)
    return reader.Execute()

def load_seg_mask(seg_dir, ref_img):
    """DICOM-SEG -> binary mask aligned to ref_img. Read with pydicom_seg; take the first segment."""
    segfiles = glob.glob(os.path.join(seg_dir, "*.dcm"))
    ds = pydicom.dcmread(sorted(segfiles)[0])
    reader = pydicom_seg.SegmentReader()
    result = reader.read(ds)
    seg_ids = sorted(result.available_segments)   # set -> sorted; take the first segment
    seg_img = result.segment_image(seg_ids[0])
    # Resample the mask onto the CT geometry (nearest neighbour)
    seg_img = sitk.Resample(seg_img, ref_img, sitk.Transform(),
                            sitk.sitkNearestNeighbor, 0, sitk.sitkUInt8)
    # Binarize to label = 1
    seg_img = sitk.Cast(seg_img > 0, sitk.sitkUInt8)
    return seg_img

# ---- Extract features per subject per role ----
feat_rows = []
for _, r in pairs.iterrows():
    pid, role = r["PatientID"], r["role"]
    try:
        ct_img = load_ct(r["CT_dir"])
        mask = load_seg_mask(r["seg_dir"], ct_img)
        res = extractor.execute(ct_img, mask)
        feats = {k: float(v) for k, v in res.items() if not k.startswith("diagnostics_")}
        feats.update({"PatientID": pid, "role": role})
        feat_rows.append(feats)
        print(f"   [ok] {pid} {role}: {len(feats)-2} features")
    except Exception as e:
        print(f"   [x] {pid} {role}: {type(e).__name__}: {e}")

feat = pd.DataFrame(feat_rows)
feat.to_csv("RIDER_features_testretest.csv", index=False, encoding="utf-8-sig")
print(f"\nWrote RIDER_features_testretest.csv ({len(feat)} rows)")

# Keep only subjects where both test and retest succeeded
ok_pid = feat.groupby("PatientID")["role"].nunique()
ok_pid = ok_pid[ok_pid == 2].index
feat = feat[feat["PatientID"].isin(ok_pid)].copy()
print(f"   subjects with both test+retest: {len(ok_pid)}")

feat_cols = [c for c in feat.columns if c not in ("PatientID", "role")]

# ---- Per-feature ICC(2,1) and ICC(3,1) ----
icc_rows = []
for fc in feat_cols:
    long = feat[["PatientID", "role", fc]].rename(columns={fc: "val"})
    if long["val"].isna().any() or long["val"].nunique() <= 1:
        continue
    try:
        icc = pg.intraclass_corr(data=long, targets="PatientID",
                                 raters="role", ratings="val")
        icc = icc.set_index("Type")
        row = {"feature": fc}
        for t, name in [("ICC2", "ICC2_1"), ("ICC3", "ICC3_1")]:
            row[name] = icc.loc[t, "ICC"]
            ci = icc.loc[t, "CI95%"]
            row[name + "_lo"], row[name + "_hi"] = float(ci[0]), float(ci[1])
        icc_rows.append(row)
    except Exception as e:
        print(f"   [ICC skipped] {fc}: {e}")

icc_df = pd.DataFrame(icc_rows).sort_values("ICC2_1", ascending=False)
icc_df["stable_ICC2_gt0.75"] = icc_df["ICC2_1"] > 0.75
icc_df["stable_ICC3_gt0.75"] = icc_df["ICC3_1"] > 0.75
icc_df.to_csv("RIDER_ICC_results.csv", index=False, encoding="utf-8-sig")

stable = icc_df.loc[icc_df["ICC2_1"] > 0.75, "feature"].tolist()
with open("RIDER_stable_features.txt", "w", encoding="utf-8") as f:
    f.write("\n".join(stable))

# ---- Summary ----
print("\n" + "="*60)
print(f"Features entering ICC: {len(icc_df)}")
print(f"ICC(2,1) > 0.75 stable: {(icc_df['ICC2_1']>0.75).sum()}")
print(f"ICC(3,1) > 0.75 stable: {(icc_df['ICC3_1']>0.75).sum()}")
print(f"Agree (both > 0.75): {((icc_df['ICC2_1']>0.75)&(icc_df['ICC3_1']>0.75)).sum()}")
print(f"\nICC2 distribution: median {icc_df['ICC2_1'].median():.3f}, "
      f"mean {icc_df['ICC2_1'].mean():.3f}")
print("\nTop 10 by ICC2:")
print(icc_df[["feature", "ICC2_1", "ICC3_1"]].head(10).to_string(index=False))
print("\nBottom 10 by ICC2 (dropped by the prefilter):")
print(icc_df[["feature", "ICC2_1", "ICC3_1"]].tail(10).to_string(index=False))
print("\nWrote RIDER_ICC_results.csv and RIDER_stable_features.txt (whitelist)."
      "\nThe whitelist is the ICC gate applied before LASSO in modeling.")
