#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
04b_lung1_convert.py
Reproducibility arm - convert Lung1 segmentations to NIfTI masks

Reads the verified raw_mapping.csv (from 04a_lung1_prep.py) and converts each
patient's segmentation to a NIfTI mask, writing per-patient NIfTI (image + mask)
and cases.csv. Handles both segmentation formats:
  - DICOM-SEG (Modality=SEG)   -> pydicom_seg (Lung1 is mostly this)
  - RTSTRUCT  (Modality=RTSTRUCT) -> dcmrtstruct2nii
Masks are resampled to the CT grid (nearest neighbour) to share geometry. Includes
a pydicom 3.x compatibility shim (restores read_file/write_file aliases).

Input  : raw_mapping.csv (from 04a); Lung1 CT + segmentation DICOM
           Sources/versions: see DATA_SOURCES.md (#Lung1)
Output : per-patient image.nii.gz + mask.nii.gz; cases.csv (case_id,image,mask)
Role   : reproducibility arm - Lung1 segmentation-to-NIfTI conversion
Method : SEG via pydicom_seg / RTSTRUCT via dcmrtstruct2nii; NN resample to CT. deterministic
Deps   : pip install pydicom-seg SimpleITK pandas   (SEG path);
         pip install dcmrtstruct2nii                (RTSTRUCT path)
Run    : python 04b_lung1_convert.py --mapping raw_mapping.csv --out <nifti_dir> --roi GTV --cases cases.csv
Env    : Python 3. No data redistributed here; see DATA_SOURCES.md.
"""

import os
import glob
import argparse
import pandas as pd
import SimpleITK as sitk

import pydicom
# pydicom 3.x compatibility shim
for _old, _new in [("read_file", "dcmread"), ("write_file", "dcmwrite")]:
    if not hasattr(pydicom, _old) and hasattr(pydicom, _new):
        setattr(pydicom, _old, getattr(pydicom, _new))


def read_ct(ct_dir):
    """Read a CT DICOM series with SimpleITK (applies RescaleSlope/Intercept -> HU)."""
    reader = sitk.ImageSeriesReader()
    files = reader.GetGDCMSeriesFileNames(ct_dir)
    if not files:
        raise RuntimeError(f"No DICOM series in CT folder: {ct_dir}")
    reader.SetFileNames(files)
    return reader.Execute()


def resample_to(ref, img):
    """Resample img onto ref grid (nearest neighbour; suitable for masks)."""
    if (img.GetSize() == ref.GetSize() and img.GetSpacing() == ref.GetSpacing()
            and img.GetOrigin() == ref.GetOrigin() and img.GetDirection() == ref.GetDirection()):
        return img
    return sitk.Resample(img, ref, sitk.Transform(), sitk.sitkNearestNeighbor, 0, sitk.sitkUInt8)


def _seg_labels(ds):
    labels = {}
    for it in getattr(ds, "SegmentSequence", []):
        labels[int(it.SegmentNumber)] = str(getattr(it, "SegmentLabel", ""))
    return labels


def _pick_segments(labels, roi):
    want = roi.lower().replace("-", "")
    chosen = [n for n, l in labels.items() if want in l.lower().replace("-", "")]
    if chosen:
        return chosen, f"segments {[labels[n] for n in chosen]}"
    return list(labels.keys()), f"'{roi}' not matched; merging all segments {list(labels.values())}"


def convert_seg(seg_file, ct, roi):
    """DICOM-SEG -> binary mask (aligned to CT). Prefer pydicom_seg; pure-pydicom fallback."""
    import numpy as np
    ds = pydicom.dcmread(seg_file)
    labels = _seg_labels(ds)
    chosen, note = _pick_segments(labels, roi)

    try:
        import pydicom_seg
        result = pydicom_seg.SegmentReader().read(ds)
        chosen2 = [n for n in result.available_segments if n in chosen] or list(result.available_segments)
        mask = None
        for n in chosen2:
            seg_img = resample_to(ct, result.segment_image(n))
            arr = sitk.GetArrayFromImage(seg_img) > 0
            mask = arr if mask is None else (mask | arr)
        m = sitk.GetImageFromArray(mask.astype("uint8")); m.CopyInformation(ct)
        return m, note + " [pydicom_seg]"
    except ImportError:
        pass  # fall through to pure-pydicom

    frames = ds.pixel_array
    if frames.ndim == 2:
        frames = frames[np.newaxis, ...]
    ct_arr = sitk.GetArrayFromImage(ct)
    mask = np.zeros(ct_arr.shape, dtype=np.uint8)
    per = ds.PerFrameFunctionalGroupsSequence
    placed, skipped = 0, 0
    for i, fg in enumerate(per):
        try:
            seg_num = int(fg.SegmentIdentificationSequence[0].ReferencedSegmentNumber)
        except Exception:
            seg_num = chosen[0]
        if seg_num not in chosen:
            continue
        ipp = [float(x) for x in fg.PlanePositionSequence[0].ImagePositionPatient]
        idx = ct.TransformPhysicalPointToIndex(tuple(ipp))
        z = int(round(idx[2]))
        fr = (frames[i] > 0)
        if 0 <= z < mask.shape[0] and fr.shape == mask.shape[1:]:
            mask[z] = np.maximum(mask[z], fr.astype(np.uint8)); placed += 1
        else:
            skipped += 1
    m = sitk.GetImageFromArray(mask); m.CopyInformation(ct)
    note += f" [pure-pydicom: placed {placed} frames, skipped {skipped}, voxels {int(mask.sum())}]"
    return m, note


def convert_rtstruct(rt_file, ct_dir, odir, roi):
    """RTSTRUCT -> NIfTI (dcmrtstruct2nii). Returns (mask_path, note)."""
    from dcmrtstruct2nii import dcmrtstruct2nii
    dcmrtstruct2nii(rt_file, ct_dir, odir)
    cands = glob.glob(os.path.join(odir, "mask_*.nii.gz"))
    pick = [c for c in cands if roi.lower().replace("-", "") in
            os.path.basename(c).lower().replace("-", "")] or cands
    return (pick[0] if pick else ""), f"RTSTRUCT structure {os.path.basename(pick[0]) if pick else 'none'}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mapping", default="raw_mapping.csv")
    ap.add_argument("--out", required=True, help="NIfTI output root")
    ap.add_argument("--roi", default="GTV", help="tumour structure keyword (Lung1 GTV-1 also matches)")
    ap.add_argument("--cases", default="cases.csv")
    args = ap.parse_args()

    df = pd.read_csv(args.mapping)
    df = df[df["status"] == "ok"]
    os.makedirs(args.out, exist_ok=True)
    print(f"[in] {len(df)} cases to convert")

    rows, fails = [], []
    for _, r in df.iterrows():
        sub, ct_dir, seg_file = r["case_id"], r["ct_dir"], r["rt_file"]
        odir = os.path.join(args.out, sub)
        os.makedirs(odir, exist_ok=True)
        img_out = os.path.join(odir, "image.nii.gz")
        msk_out = os.path.join(odir, "mask.nii.gz")

        if os.path.exists(img_out) and os.path.exists(msk_out):
            rows.append((sub, img_out, msk_out)); print(f"  [skip-exist] {sub}"); continue

        try:
            modality = str(getattr(pydicom.dcmread(seg_file, stop_before_pixels=True), "Modality", "")).upper()
            ct = read_ct(ct_dir)

            if modality == "SEG":
                mask, note = convert_seg(seg_file, ct, args.roi)
                sitk.WriteImage(ct, img_out)
                sitk.WriteImage(mask, msk_out)
            elif modality == "RTSTRUCT":
                mpath, note = convert_rtstruct(seg_file, ct_dir, odir, args.roi)
                img_dc = os.path.join(odir, "image.nii.gz")
                if os.path.exists(img_dc):
                    img_out = img_dc
                if mpath and os.path.exists(mpath):
                    sitk.WriteImage(resample_to(read_ct(ct_dir), sitk.ReadImage(mpath)), msk_out)
                else:
                    raise RuntimeError("RTSTRUCT target structure mask not found (check --roi)")
            else:
                raise RuntimeError(f"Unknown segmentation Modality={modality!r}")

            rows.append((sub, img_out, msk_out))
            print(f"  [ok] {sub}  ({modality})  {note}")
        except Exception as e:
            fails.append((sub, str(e)))
            print(f"  [fail] {sub}: {e}")

    pd.DataFrame(rows, columns=["case_id", "image", "mask"]).to_csv(args.cases, index=False, encoding="utf-8")
    print(f"\n[done] ok {len(rows)} / failed {len(fails)} -> {args.cases}")
    for s, e in fails[:10]:
        print(f"   - {s}: {e}")


if __name__ == "__main__":
    main()
