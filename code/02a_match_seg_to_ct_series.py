#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
match_seg_to_ct_series.py   (suggested repo path: preprocessing/match_seg_to_ct_series.py)

For each DICOM-SEG, find the CT series it was drawn on and attach that
series' acquisition parameters.

Input  : DICOM-SEG files (NSCLC-Radiogenomics, local copy)
         + ct_series_params.csv  (produced by extract_ct_params.py)
Output : seg_referenced_ct_params.csv
Role   : preprocessing. Reports the acquisition distribution of the CT series
         actually used for segmentation. Run extract_ct_params.py first.

Anti-hang: read only one DICOM header per folder to detect SEG modality.

Dependencies: pip install pydicom pandas
Run         : python match_seg_to_ct_series.py          (uses ROOT below)
              python match_seg_to_ct_series.py <root>   (override the root)
"""
import os, sys
import pydicom
import pandas as pd

# ==== CONFIG: set these before running ====
ROOT = "SET_ME/NSCLC-Radiogenomics"   # set to your local NSCLC-Radiogenomics root (see DATA_SOURCES.md)
SERIES_CSV = "ct_series_params.csv"    # output of extract_ct_params.py (same working dir)

def ref_ct_series(ds):
    # Preferred: SEG top-level ReferencedSeriesSequence -> source CT series UID.
    try:
        return str(ds.ReferencedSeriesSequence[0].SeriesInstanceUID)
    except Exception:
        pass
    # Fallback: SharedFunctionalGroups -> Derivation -> SourceImage.
    # Many SEGs only carry a SOP UID here, so the series UID may come back empty.
    try:
        sfg = ds.SharedFunctionalGroupsSequence[0]
        src = sfg.DerivationImageSequence[0].SourceImageSequence[0]
        return str(getattr(src, "SeriesInstanceUID", ""))
    except Exception:
        return ""

def main(root):
    segs = []; ndir = 0
    for cur, _d, files in os.walk(root):
        dcms = [f for f in files if f.lower().endswith(".dcm")]
        if not dcms: continue
        ndir += 1
        if ndir % 200 == 0: print(f"  ...{ndir} folders", flush=True)
        # Read one header to check Modality; only parse fully if it is a SEG.
        try:
            m = pydicom.dcmread(os.path.join(cur, dcms[0]), stop_before_pixels=True,
                                force=True, specific_tags=["Modality"])
        except Exception:
            continue
        if getattr(m, "Modality", "") != "SEG":
            continue
        for f in dcms:  # a SEG folder usually holds a single file
            try:
                ds = pydicom.dcmread(os.path.join(cur, f), stop_before_pixels=True, force=True)
            except Exception:
                continue
            segs.append({"PatientID": str(getattr(ds, "PatientID", "")),
                         "SEG_file": f,
                         "Ref_CT_SeriesUID": ref_ct_series(ds)})
    seg = pd.DataFrame(segs)
    print(f"\nSEG count: {len(seg)} | referenced CT series found: {(seg['Ref_CT_SeriesUID']!='').sum()}")

    sp = pd.read_csv(SERIES_CSV, dtype=str)
    m = seg.merge(sp, left_on="Ref_CT_SeriesUID", right_on="SeriesInstanceUID",
                  how="left", suffixes=("", "_ct"))
    m.to_csv("seg_referenced_ct_params.csv", index=False)

    matched = m["SliceThickness"].notna().sum()
    print(f"\n== Acquisition params of the SEG-referenced CT series ==  matched: {matched}/{len(m)}")
    print("\nContrast phase:");     print(m["contrast_guess"].value_counts(dropna=False))
    print("\nSlice thickness:");    print(m["SliceThickness"].value_counts(dropna=False).head(15))
    print("\nConvolution kernel:"); print(m["ConvolutionKernel"].value_counts(dropna=False).head(15))
    print("\nManufacturer:");       print(m["Manufacturer"].value_counts(dropna=False))
    miss = m[m["SliceThickness"].isna()]
    if len(miss):
        print(f"\nSEG with no matched CT params: {len(miss)} (referenced UID not in {SERIES_CSV})")
        print(miss[["PatientID","Ref_CT_SeriesUID"]].head(10).to_string(index=False))
    print("\nWrote: seg_referenced_ct_params.csv")

if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ROOT)
