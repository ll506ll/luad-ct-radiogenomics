#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
extract_ct_params.py   (suggested repo path: preprocessing/extract_ct_params.py)

Extract CT acquisition parameters for the NSCLC-Radiogenomics cohort:
contrast phase, slice thickness, convolution kernel, scanner, etc.

Input  : CT DICOM series (NSCLC-Radiogenomics, local copy)
Output : ct_series_params.csv / ct_only_params.csv / ct_patient_summary.csv
Role   : preprocessing / acquisition audit. Characterizes acquisition
         heterogeneity and provides candidate harmonization covariates
         (slice thickness / convolution kernel). Not tied to a single figure.

Anti-hang: read only one DICOM header per series folder.

Dependencies: pip install pydicom pandas
Run         : python extract_ct_params.py             (uses CT_ROOT below)
              python extract_ct_params.py <CT_dir>    (override the root on the command line)
"""
import os, sys
import pydicom
import pandas as pd
from collections import defaultdict

# ==== CONFIG: set this before running ====
# CT_ROOT = local folder that the TCIA manifest downloaded the dataset into.
CT_ROOT = "SET_ME/NSCLC-Radiogenomics"   # set to your local NSCLC-Radiogenomics root (see DATA_SOURCES.md)

TAGS = ["Modality","PatientID","SeriesInstanceUID","StudyDate","SeriesDescription",
        "ProtocolName","ContrastBolusAgent","SliceThickness","PixelSpacing",
        "ConvolutionKernel","KVP","ImageType","Manufacturer","ManufacturerModelName","BodyPartExamined"]

def g(ds, name, default=""):
    # Safe getattr -> string; join multi-valued DICOM elements with a backslash.
    v = getattr(ds, name, default)
    if v is None: return default
    if isinstance(v, (list, pydicom.multival.MultiValue)):
        return "\\".join(str(x) for x in v)
    return str(v)

def contrast_guess(desc, agent, itype):
    # Heuristic contrast-phase label from SeriesDescription + recorded contrast agent.
    d = (desc or "").lower()
    nc = any(k in d for k in ["non-contrast","noncontrast","w/o","without","unenhanced","plain"," nc","nc "])
    cc = any(k in d for k in ["c+","contrast","enhanc","arterial","venous","portal","delayed","angio","w/ "])
    if str(agent).strip():       # a contrast agent is recorded -> enhanced
        return "contrast"
    if cc and not nc: return "contrast"
    if nc and not cc: return "non_contrast"
    return "review"              # ambiguous -> needs manual review

def main(root):
    rows = []; ndir = 0
    for cur, _d, files in os.walk(root):
        dcms = [f for f in files if f.lower().endswith(".dcm")]
        if not dcms: continue
        ndir += 1
        if ndir % 200 == 0: print(f"  ...{ndir} series folders", flush=True)
        try:
            ds = pydicom.dcmread(os.path.join(cur, dcms[0]), stop_before_pixels=True,
                                 specific_tags=TAGS, force=True)
        except Exception:
            continue
        desc, agent, itype = g(ds,"SeriesDescription"), g(ds,"ContrastBolusAgent"), g(ds,"ImageType")
        rows.append({
            "PatientID": g(ds,"PatientID"), "Modality": g(ds,"Modality"), "StudyDate": g(ds,"StudyDate"),
            "SeriesDescription": desc, "ProtocolName": g(ds,"ProtocolName"),
            "SliceThickness": g(ds,"SliceThickness"), "PixelSpacing": g(ds,"PixelSpacing"),
            "ConvolutionKernel": g(ds,"ConvolutionKernel"), "KVP": g(ds,"KVP"),
            "ContrastBolusAgent": agent, "ImageType": itype,
            "Manufacturer": g(ds,"Manufacturer"), "Model": g(ds,"ManufacturerModelName"),
            "BodyPart": g(ds,"BodyPartExamined"), "n_slices": len(dcms),
            "contrast_guess": contrast_guess(desc, agent, itype),
            "SeriesInstanceUID": g(ds,"SeriesInstanceUID")})
    df = pd.DataFrame(rows).sort_values(["PatientID","Modality"])
    df.to_csv("ct_series_params.csv", index=False)
    ct = df[df["Modality"] == "CT"].copy()
    ct.to_csv("ct_only_params.csv", index=False)
    summ = (ct.groupby("PatientID").agg(
                n_ct_series=("SeriesInstanceUID","nunique"),
                slice_thicks=("SliceThickness", lambda s: sorted(set(s))),
                kernels=("ConvolutionKernel", lambda s: sorted(set(s))),
                contrast=("contrast_guess", lambda s: sorted(set(s)))).reset_index())
    summ.to_csv("ct_patient_summary.csv", index=False)

    print(f"\nCT series {len(ct)} | patients {ct['PatientID'].nunique()}", flush=True)
    print("\nContrast-phase guess (CT series):"); print(ct["contrast_guess"].value_counts())
    print("\nSlice thickness:");    print(ct["SliceThickness"].value_counts().head(15))
    print("\nConvolution kernel:"); print(ct["ConvolutionKernel"].value_counts().head(15))
    print("\nManufacturer:");       print(ct["Manufacturer"].value_counts())
    n_multi = (summ["n_ct_series"] > 1).sum()
    print(f"\nPatients with multiple CT series: {n_multi} (pick the SEG-referenced series for features)")
    print("Wrote: ct_series_params.csv / ct_only_params.csv / ct_patient_summary.csv")

if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else CT_ROOT)
