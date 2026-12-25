#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
08c_extract_lung1.py
Survival input prep - external Lung1 density score + survival table

For the Lung1 (NSCLC-Radiomics) LUAD subset: convert each patient's segmentation
to a GTV mask, extract original_glcm_JointAverage with the frozen PyRadiomics
parameters, apply the frozen standardisation score = (raw - 32.44) / 8.91, and
join survival time/event -> surv_Lung1_51.csv (consumed by the survival analysis).

PyRadiomics settings must match the primary 88-case extraction exactly; if the
original used a .yaml, replace SETTINGS with RadiomicsFeatureExtractor(<yaml>).

Input  : Lung1 DICOM (per-patient CT + RTSTRUCT/SEG); LUAD ID list; clinical CSV
           Sources/versions: see DATA_SOURCES.md (#Lung1)
Output : surv_Lung1_51.csv (columns: id, score, time, event)
Role   : survival input prep - external Lung1 cohort
Method : GTV mask (dcmrtstruct2nii / pydicom_seg) -> PyRadiomics JointAverage ->
         frozen standardisation -> join survival. deterministic
Deps   : pip install pyradiomics dcmrtstruct2nii pydicom-seg pydicom SimpleITK pandas
Run    : python 08c_extract_lung1.py   (set DATA_ROOT / paths below)
Env    : Python 3. No data redistributed here; see DATA_SOURCES.md.
"""
import os, glob
import pandas as pd
import pydicom
from radiomics import featureextractor
from dcmrtstruct2nii import dcmrtstruct2nii

# ---- Configuration: set DATA_ROOT to the local data root ----
DATA_ROOT = "SET_ME"
LUNG1_DIR = os.path.join(DATA_ROOT, "Lung1/NSCLC-Radiomics")                          # folder holding LUNG1-xxx cases
LIST_CSV  = os.path.join(DATA_ROOT, "Lung1/Lung1_LUAD_download_list.csv")             # LUAD list (column: Case ID)
CLIN_CSV  = os.path.join(DATA_ROOT, "Lung1/NSCLC-Radiomics-Lung1.clinical-version3-Oct-2019.csv")
WORK_DIR  = "results/lung1_work"                                                      # intermediate NIfTI
OUT_CSV   = "surv_Lung1_51.csv"
MEAN, SD  = 32.44, 8.91          # frozen training standardisation (as at signature lock)

os.makedirs(WORK_DIR, exist_ok=True)

# ---- LUAD IDs + clinical (survival only) ----
ids = pd.read_csv(LIST_CSV)["Case ID"].astype(str).str.strip().tolist()
print(f"LUAD cases = {len(ids)} (from list)")
clin = pd.read_csv(CLIN_CSV)
TIME, EVENT, PID = "Survival.time", "deadstatus.event", "PatientID"   # Lung1 standard columns

# ---- PyRadiomics: frozen params, Original + glcm only ----
SETTINGS = {"binWidth": 25, "resampledPixelSpacing": [1, 1, 1],
            "interpolator": "sitkBSpline", "normalize": False, "label": 1}
ex = featureextractor.RadiomicsFeatureExtractor(**SETTINGS)
ex.disableAllImageTypes(); ex.enableImageTypeByName("Original")
ex.disableAllFeatures(); ex.enableFeatureClassByName("glcm")

def find_patient_dir(base, pid):
    """Recursively find a folder named pid under base."""
    for root, dirs, _ in os.walk(base):
        if pid in dirs:
            return os.path.join(root, pid)
    return None

def scan_series(patient_dir):
    """Classify all series under a case by Modality; return CT dir / RTSTRUCT / SEG + inventory."""
    ct_dir = rt_file = seg_file = None
    info = []
    for root, _, files in os.walk(patient_dir):
        dcms = [f for f in files if f.lower().endswith(".dcm")]
        if not dcms:
            continue
        try:
            mod = pydicom.dcmread(os.path.join(root, dcms[0]), stop_before_pixels=True).Modality
        except Exception:
            mod = "?"
        info.append((mod, len(dcms), os.path.basename(root)))
        if mod == "CT" and len(dcms) > 5:
            ct_dir = root
        elif mod == "RTSTRUCT":
            rt_file = os.path.join(root, dcms[0])
        elif mod == "SEG":
            seg_file = os.path.join(root, dcms[0])
    return ct_dir, rt_file, seg_file, info

def seg_to_mask(seg_file, ct_dir, out_dir):
    """DICOM-SEG -> GTV mask (.nii.gz), CT written alongside; mask resampled to CT grid."""
    import SimpleITK as sitk
    import pydicom_seg
    rdr = sitk.ImageSeriesReader()
    rdr.SetFileNames(rdr.GetGDCMSeriesFileNames(ct_dir))
    ct_img = rdr.Execute()
    dcm = pydicom.dcmread(seg_file)
    res = pydicom_seg.SegmentReader().read(dcm)
    segs = sorted(res.available_segments)
    labels, gtv_num = {}, None
    for s in dcm.SegmentSequence:
        num = int(s.SegmentNumber)
        lab = str(getattr(s, "SegmentLabel", ""))
        labels[num] = lab
        if any(k in lab.upper() for k in ("GTV", "TUMOR", "TUMOUR", "NEOPLASM", "PRIMARY")):
            gtv_num = num
    if gtv_num is None:
        gtv_num = segs[0]
    mask = res.segment_image(gtv_num)
    mask = sitk.Resample(mask, ct_img, sitk.Transform(), sitk.sitkNearestNeighbor, 0, sitk.sitkUInt8)
    os.makedirs(out_dir, exist_ok=True)
    img_p = os.path.join(out_dir, "image.nii.gz")
    msk_p = os.path.join(out_dir, "mask_GTV.nii.gz")
    sitk.WriteImage(ct_img, img_p); sitk.WriteImage(mask, msk_p)
    return img_p, msk_p

rows, skipped = [], []
for pid in ids:
    pdir = find_patient_dir(LUNG1_DIR, pid)
    if not pdir:
        skipped.append((pid, "case folder not found")); continue
    ct_dir, rt_file, seg_file, info = scan_series(pdir)
    if not ct_dir:
        skipped.append((pid, "no CT series")); continue
    out = os.path.join(WORK_DIR, pid)
    img = masks = None
    try:
        if rt_file:                                     # RTSTRUCT (dcmrtstruct2nii) preferred
            dcmrtstruct2nii(rt_file, ct_dir, out)
            img = os.path.join(out, "image.nii.gz")
            masks = (glob.glob(os.path.join(out, "mask_*GTV*1*.nii.gz"))
                     or glob.glob(os.path.join(out, "mask_*GTV*.nii.gz")))
        elif seg_file:                                  # else DICOM-SEG (pydicom_seg)
            img, m = seg_to_mask(seg_file, ct_dir, out)
            masks = [m]
        else:
            skipped.append((pid, "no RTSTRUCT or SEG")); continue
    except Exception as e:
        skipped.append((pid, f"conversion failed: {e}")); continue
    if not masks:
        skipped.append((pid, "no GTV mask")); continue
    try:
        ja = float(ex.execute(img, masks[0])["original_glcm_JointAverage"])
    except Exception as e:
        skipped.append((pid, f"extraction failed: {e}")); continue
    rows.append({"id": pid, "glcm_JointAverage": ja})
    print(f"[ok] {pid}  JointAverage={ja:.2f}")

print(f"\nok {len(rows)} cases; skipped {len(skipped)}")
for pid, why in skipped:
    print(f"  [skip] {pid}: {why}")

# ---- score + join survival ----
feat = pd.DataFrame(rows)
feat["score"] = (feat["glcm_JointAverage"] - MEAN) / SD
m = feat.merge(clin[[PID, TIME, EVENT]].rename(
        columns={PID: "id", TIME: "time", EVENT: "event"}), on="id")
m = m[["id", "score", "time", "event"]].dropna()
m = m[(m["time"] > 0) & (m["event"].isin([0, 1]))]
m.to_csv(OUT_CSV, index=False)
print(f"\nWrote {OUT_CSV}: {len(m)} cases, events {int(m['event'].sum())}, "
      f"score range {m['score'].min():.2f}..{m['score'].max():.2f}")
