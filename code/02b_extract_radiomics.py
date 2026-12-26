#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
extract_radiomics.py   (suggested repo path: imaging/extract_features.py)

Radiomics feature extraction for the LUAD CT cohort (IBSI-compliant, PyRadiomics).

Input  : CT DICOM series + DICOM-SEG masks (NSCLC-Radiogenomics, local copy)
Output : radiomics_features_88.csv  ->  88 cases x 107 features
Role   : feature matrix feeding the imaging classifier chain (manuscript Fig 2)

Pipeline:
  index CT series and SEG objects
  -> locate the CT series referenced by each SEG
  -> convert DICOM-SEG to a mask and resample it onto the CT grid
  -> extract features

Anti-hang: read only one DICOM header per folder when building the index;
           load each CT volume via SimpleITK's series reader.

Dependencies: pip install pyradiomics SimpleITK pydicom pydicom-seg pandas
Run         : python extract_radiomics.py   (set LIMIT small first for a smoke test)
"""
import os, sys
import numpy as np
import pandas as pd
import pydicom
import SimpleITK as sitk
import pydicom_seg
from radiomics import featureextractor
import logging
logging.getLogger("radiomics").setLevel(logging.ERROR)

# ==== CONFIG: set these before running ====
# ROOT = local folder that the TCIA manifest downloaded the dataset into.
ROOT  = "SET_ME/NSCLC-Radiogenomics"   # set to your local NSCLC-Radiogenomics root (see DATA_SOURCES.md)
OUT   = "radiomics_features_88.csv"
LIMIT = None          # <<< set e.g. 3 for a smoke test; use None to run the full cohort
CORE88_ONLY = True    # keep only the analysis cohort listed in CORE88 below

# CORE88 = the analysis cohort, given as de-identified public subject IDs from
# NSCLC-Radiogenomics (TCIA). These are NOT private patient identifiers; they are
# the dataset's published de-identified IDs, listed here so the included cases
# are reproducible.
CORE88 = ["R01-%03d" % i for i in [3,5,6,12,13,14,15,16,17,21,22,23,24,26,28,32,33,34,35,37,
  43,48,51,52,54,56,57,59,60,61,62,63,66,67,68,72,76,77,78,79,80,81,83,84,89,91,94,96,97,98,99,
  100,103,104,105,106,107,109,110,111,112,113,115,116,117,120,122,123,125,126,127,128,129,130,
  131,132,133,134,136,137,138,139,140,141,142,144,145,146]]

def index_series_and_segs(root):
    # Walk the dataset once; per folder read a single DICOM header to learn its Modality.
    ct_dir, segs, ndir = {}, [], 0
    for cur, _d, files in os.walk(root):
        dcms = [f for f in files if f.lower().endswith(".dcm")]
        if not dcms: continue
        ndir += 1
        if ndir % 200 == 0: print(f"  ...{ndir} folders", flush=True)
        try:
            ds = pydicom.dcmread(os.path.join(cur, dcms[0]), stop_before_pixels=True, force=True,
                  specific_tags=["Modality","SeriesInstanceUID","PatientID","ReferencedSeriesSequence"])
        except Exception:
            continue
        mod = getattr(ds, "Modality", "")
        if mod == "CT":
            # Map CT SeriesInstanceUID -> folder, so a SEG can later find its source series.
            uid = str(getattr(ds, "SeriesInstanceUID", ""))
            if uid: ct_dir[uid] = cur
        elif mod == "SEG":
            ref = ""
            try: ref = str(ds.ReferencedSeriesSequence[0].SeriesInstanceUID)
            except Exception: pass
            segs.append({"folder": cur, "file": dcms[0],
                         "PatientID": str(getattr(ds, "PatientID", "")), "ref_ct_uid": ref})
    return ct_dir, segs

def load_ct(folder):
    # Read a full CT volume from a folder of slices.
    r = sitk.ImageSeriesReader()
    ids = r.GetGDCMSeriesIDs(folder)
    files = r.GetGDCMSeriesFileNames(folder, ids[0]) if ids else r.GetGDCMSeriesFileNames(folder)
    r.SetFileNames(files)
    return r.Execute()

def load_seg_mask(seg_path, ref):
    # Read DICOM-SEG, take the first segment (= tumor), binarize, resample onto the CT grid.
    res = pydicom_seg.SegmentReader().read(pydicom.dcmread(seg_path))
    seg_id = sorted(res.available_segments)[0]           # available_segments is a set
    m = res.segment_image(seg_id)                        # first segment = tumor
    m = sitk.Cast(m > 0, sitk.sitkUInt8)                 # binarize -> label 1
    return sitk.Resample(m, ref, sitk.Transform(), sitk.sitkNearestNeighbor, 0, sitk.sitkUInt8)

def main():
    print("Indexing CT series and SEG objects...", flush=True)
    ct_dir, segs = index_series_and_segs(ROOT)
    print(f"CT series {len(ct_dir)} | SEG {len(segs)}", flush=True)
    # Extraction settings (equivalent to Params_LUAD_CT.yaml; inlined here to avoid
    # YAML encoding issues). These define the locked feature extraction.
    settings = {'resampledPixelSpacing': [1, 1, 1], 'interpolator': 'sitkBSpline',
                'binWidth': 25, 'normalize': False, 'label': 1,
                'geometryTolerance': 0.001, 'correctMask': True,
                'minimumROIDimensions': 2, 'minimumROISize': 8}
    ex = featureextractor.RadiomicsFeatureExtractor(**settings)
    # Defaults: Original image type only + all feature classes
    # (shape/firstorder/glcm/glrlm/glszm/gldm/ngtdm).
    rows, fails, n = [], [], 0
    for s in segs:
        pid = s["PatientID"]
        if CORE88_ONLY and pid not in CORE88: continue
        if LIMIT and n >= LIMIT: break
        n += 1
        if s["ref_ct_uid"] not in ct_dir:
            fails.append((pid, "no referenced CT series")); continue
        try:
            ct = load_ct(ct_dir[s["ref_ct_uid"]])
            mask = load_seg_mask(os.path.join(s["folder"], s["file"]), ct)
            if sitk.GetArrayFromImage(mask).sum() == 0:
                fails.append((pid, "empty mask")); continue
            feat = ex.execute(ct, mask)
            row = {"PatientID": pid}
            row.update({k: float(v) for k, v in feat.items() if not k.startswith("diagnostics")})
            rows.append(row); print(f"  [ok] {pid}  ({len(row)-1} features)", flush=True)
        except Exception as e:
            fails.append((pid, str(e)[:90])); print(f"  [x] {pid}: {str(e)[:90]}", flush=True)
    df = pd.DataFrame(rows)
    if len(df): df.to_csv(OUT, index=False)
    print(f"\nDone: {len(df)} cases x {max(df.shape[1]-1,0)} features -> {OUT}")
    if fails:
        print(f"Failed {len(fails)}:")
        for pid, why in fails: print(f"  {pid}: {why}")

if __name__ == "__main__":
    main()
