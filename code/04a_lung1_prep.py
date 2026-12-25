#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
04a_lung1_prep.py
Reproducibility arm - locate Lung1 CT + RTSTRUCT/SEG and convert to NIfTI

For the TCIA NSCLC-Radiomics (Lung1) DICOM download:
  1) read metadata.csv to locate each patient's CT series folder + structure file;
  2) restrict to the LUAD subset via the provided ID list;
  3) convert CT + RTSTRUCT to per-patient NIfTI (image.nii.gz + mask_<ROI>.nii.gz)
     with dcmrtstruct2nii;
  4) write cases.csv for 04c_eroded_voi_extract.py.

Consistency note: eroded-VOI reproducibility must use the SAME mask used for the
original feature extraction. If the original masks were produced by
dcmrtstruct2nii with the same ROI, the output here is consistent; otherwise point
the downstream cases.csv at the existing NIfTI instead of re-converting.

Input  : Lung1 DICOM manifest (metadata.csv) + LUAD ID list
           Sources/versions: see DATA_SOURCES.md (#Lung1)
Output : raw_mapping.csv (CT/structure locations), cases.csv (case_id,image,mask)
Role   : reproducibility arm - Lung1 DICOM-to-NIfTI preparation
Method : metadata-driven location + dcmrtstruct2nii conversion. deterministic
Deps   : pip install dcmrtstruct2nii pandas
Run    : python 04a_lung1_prep.py --manifest <manifest_dir> --luad-list <ids.csv> --out <nifti_dir> --roi GTV-1
Env    : Python 3. No data redistributed here; see DATA_SOURCES.md.
"""

import os
import re
import glob
import argparse
import pandas as pd


def find_col(cols, *keys):
    """Fuzzy column match (case-insensitive; all keywords must be contained)."""
    low = {c.lower(): c for c in cols}
    for c_low, c in low.items():
        if all(k.lower() in c_low for k in keys):
            return c
    return None


def detect_subject_col(df):
    """Find the column holding LUNG1-xxx style IDs in the LUAD list."""
    for c in df.columns:
        vals = df[c].astype(str)
        if vals.str.contains(r"LUNG1[-_ ]?\d", case=False, regex=True).mean() > 0.5:
            return c
    for c in df.columns:
        if re.search(r"subject|patient|\bid\b|case", c, re.IGNORECASE):
            return c
    return df.columns[0]


def norm_subject(s):
    """Normalise case IDs for cross-table matching (strip spaces, upper-case)."""
    return re.sub(r"\s+", "", str(s)).upper()


def resolve(manifest, file_location):
    """metadata File Location is usually relative; join it onto the manifest root."""
    fl = str(file_location).strip().lstrip(".").lstrip("\\/").replace("\\", os.sep).replace("/", os.sep)
    return os.path.join(manifest, fl)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True, help="folder containing metadata.csv")
    ap.add_argument("--luad-list", required=True, help="Lung1 LUAD ID list CSV")
    ap.add_argument("--out", required=True, help="NIfTI output root")
    ap.add_argument("--roi", default="GTV-1", help="tumour structure name in RTSTRUCT (Lung1 usually GTV-1)")
    ap.add_argument("--cases", default="cases.csv", help="output cases.csv")
    args = ap.parse_args()

    meta_path = os.path.join(args.manifest, "metadata.csv")
    if not os.path.exists(meta_path):
        cand = glob.glob(os.path.join(args.manifest, "**", "metadata.csv"), recursive=True)
        if cand:
            meta_path = cand[0]
        else:
            raise SystemExit(f"metadata.csv not found under {args.manifest}")
    print(f"[meta] {meta_path}")

    meta = pd.read_csv(meta_path)
    c_sub = find_col(meta.columns, "subject") or find_col(meta.columns, "patient")
    c_mod = find_col(meta.columns, "modality")
    c_loc = find_col(meta.columns, "file", "location") or find_col(meta.columns, "location")
    print(f"[meta] columns: subject={c_sub!r}, modality={c_mod!r}, location={c_loc!r}")
    if not all([c_sub, c_mod, c_loc]):
        print("  [warn] columns not fully recognised; actual columns:", list(meta.columns))
        return

    luad = pd.read_csv(args.luad_list)
    c_id = detect_subject_col(luad)
    luad_ids = set(luad[c_id].map(norm_subject))
    print(f"[luad] id column={c_id!r}, LUAD cases={len(luad_ids)}")

    meta["_sub"] = meta[c_sub].map(norm_subject)
    meta = meta[meta["_sub"].isin(luad_ids)]
    print(f"[meta] series rows within LUAD list: {len(meta)}")

    mapping = []
    for sub, g in meta.groupby("_sub"):
        ct_rows = g[g[c_mod].astype(str).str.upper().str.contains("CT")]
        rt_rows = g[g[c_mod].astype(str).str.upper().str.contains("RTSTRUCT|SEG")]
        if ct_rows.empty or rt_rows.empty:
            mapping.append((sub, "", "", f"CT={len(ct_rows)},RT={len(rt_rows)} incomplete"))
            continue
        if find_col(g.columns, "number", "image"):
            nimg = find_col(g.columns, "number", "image")
            ct_rows = ct_rows.sort_values(nimg, ascending=False)   # CT: most slices
        ct_dir = resolve(args.manifest, ct_rows.iloc[0][c_loc])
        rt_dir = resolve(args.manifest, rt_rows.iloc[0][c_loc])
        rt_files = glob.glob(os.path.join(rt_dir, "*.dcm"))
        rt_file = rt_files[0] if rt_files else ""
        ok = os.path.isdir(ct_dir) and bool(rt_file)
        mapping.append((sub, ct_dir, rt_file, "ok" if ok else "path missing"))

    raw = pd.DataFrame(mapping, columns=["case_id", "ct_dir", "rt_file", "status"])
    raw.to_csv("raw_mapping.csv", index=False, encoding="utf-8-sig")
    n_ok = (raw["status"] == "ok").sum()
    print(f"[map] located {n_ok}/{len(raw)} cases -> raw_mapping.csv")

    try:
        from dcmrtstruct2nii import dcmrtstruct2nii
    except Exception:
        print("\n[!] dcmrtstruct2nii not installed; conversion skipped. "
              "Check raw_mapping.csv, then `pip install dcmrtstruct2nii` and re-run.")
        return

    os.makedirs(args.out, exist_ok=True)
    rows = []
    for _, r in raw[raw["status"] == "ok"].iterrows():
        sub, ct_dir, rt_file = r["case_id"], r["ct_dir"], r["rt_file"]
        odir = os.path.join(args.out, sub)
        img = os.path.join(odir, "image.nii.gz")
        msk = os.path.join(odir, f"mask_{args.roi}.nii.gz")
        try:
            if not (os.path.exists(img) and os.path.exists(msk)):
                os.makedirs(odir, exist_ok=True)
                dcmrtstruct2nii(rt_file, ct_dir, odir)
            if not os.path.exists(msk):
                cand = glob.glob(os.path.join(odir, "mask_*.nii.gz"))
                cand = [c for c in cand if args.roi.lower().replace("-", "") in
                        os.path.basename(c).lower().replace("-", "")] or cand
                msk = cand[0] if cand else msk
            if os.path.exists(img) and os.path.exists(msk):
                rows.append((sub, img, msk)); print(f"  [ok] {sub}")
            else:
                print(f"  [skip] {sub}: image/mask not found after conversion (check --roi)")
        except Exception as e:
            print(f"  [skip] {sub}: conversion failed {e}")

    pd.DataFrame(rows, columns=["case_id", "image", "mask"]).to_csv(
        args.cases, index=False, encoding="utf-8")
    print(f"\n[done] converted {len(rows)} cases -> {args.cases}")


if __name__ == "__main__":
    main()
