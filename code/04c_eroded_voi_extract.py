#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
04c_eroded_voi_extract.py
Reproducibility arm - eroded-VOI segmentation reproducibility (feature extraction)

Segmentation reproducibility by the eroded-VOI method (after Zwanenburg et al.,
2019 (Sci Rep 9:614, doi:10.1038/s41598-018-36938-4)): each tumour mask is
eroded by one voxel to generate a second segmentation, and features are
re-extracted with the SAME frozen PyRadiomics parameters, giving original-VOI vs
eroded-VOI feature pairs for ICC computation (done in 04d_eroded_voi_icc.R).

Extraction is in Python to match the primary pipeline exactly (same binWidth /
resampling / interpolation / no normalisation), so ICC is not confounded by
pipeline differences.

Input  : cases.csv (case_id,image,mask) from 04a/04b; frozen params .yaml
           Sources/versions: see DATA_SOURCES.md (#Lung1)
Output : eroded_voi_features.csv (long: case_id, feature, original, eroded)
Role   : reproducibility arm - eroded-VOI feature extraction
Method : one-voxel binary erosion of the mask; PyRadiomics re-extraction with
         frozen params. deterministic
Deps   : pip install pyradiomics SimpleITK scipy numpy
Run    : python 04c_eroded_voi_extract.py --manifest cases.csv --out eroded_voi_features.csv --params <params.yaml>
Env    : Python 3. No data redistributed here; see DATA_SOURCES.md.
"""

import os
import csv
import argparse
import logging

import numpy as np
import SimpleITK as sitk
from scipy.ndimage import binary_erosion, generate_binary_structure
from radiomics import featureextractor

logging.getLogger("radiomics").setLevel(logging.ERROR)

# Frozen parameters: must match the primary extraction (used only when no yaml given)
DEFAULT_SETTINGS = {
    "binWidth": 25,
    "resampledPixelSpacing": [1, 1, 1],
    "interpolator": "sitkBSpline",
    "normalize": False,
    "label": 1,
    "geometryTolerance": 1e-3,
}


def load_extractor(params_path):
    """Use the original yaml if given; otherwise DEFAULT_SETTINGS + Original image + all features."""
    if params_path and os.path.exists(params_path):
        # pyradiomics may read yaml as GBK on Chinese Windows; non-ASCII comments can crash it.
        # Read with adaptive encoding -> normalise smart quotes -> strip residual non-ASCII
        # (all in comments) -> feed a pure-ASCII temp yaml; parameters unchanged.
        text = None
        for enc in ("utf-8-sig", "utf-8", "gbk", "latin-1"):
            try:
                with open(params_path, encoding=enc) as f:
                    text = f.read()
                break
            except UnicodeDecodeError:
                continue
        if text is None:
            text = open(params_path, encoding="latin-1").read()
        for a, b in {"\u201c": '"', "\u201d": '"', "\u2018": "'", "\u2019": "'",
                     "\u2013": "-", "\u2014": "-"}.items():
            text = text.replace(a, b)
        text = text.encode("ascii", "ignore").decode("ascii")
        import tempfile
        tmp = os.path.join(tempfile.gettempdir(), "params_ascii.yaml")
        with open(tmp, "w", encoding="ascii") as f:
            f.write(text)
        ext = featureextractor.RadiomicsFeatureExtractor(tmp)
        print(f"[params] loaded yaml (encoding-cleaned): {params_path}")
    else:
        ext = featureextractor.RadiomicsFeatureExtractor(**DEFAULT_SETTINGS)
        ext.disableAllImageTypes()
        ext.enableImageTypeByName("Original")   # Original image only, no wavelet/LoG
        ext.enableAllFeatures()
        print("[params] no yaml provided; using DEFAULT_SETTINGS (verify it matches the primary extraction)")
    return ext


def pick_label(mask_arr, requested_label):
    """Determine the mask label value: use requested; else the most frequent non-zero value."""
    vals, counts = np.unique(mask_arr[mask_arr != 0], return_counts=True)
    if vals.size == 0:
        return None
    if requested_label in vals:
        return requested_label
    auto = int(vals[np.argmax(counts)])
    print(f"  [warn] label={requested_label} absent; using label={auto} (non-zero mode)")
    return auto


def erode_mask(mask_img, label, mode, connectivity, iterations):
    """Erode the mask for the given label. Returns (eroded sitk mask, n_orig, n_eroded).
    mode='3d' uses a 3D structuring element; mode='2d' erodes each axial slice in 2D
    (better for thick-slice CT, avoids over-erosion along z)."""
    arr = sitk.GetArrayFromImage(mask_img)        # [z, y, x]
    binmask = (arr == label)

    if mode == "2d":
        struct2d = generate_binary_structure(2, connectivity)
        eroded = np.zeros_like(binmask)
        for z in range(binmask.shape[0]):
            if binmask[z].any():
                eroded[z] = binary_erosion(binmask[z], structure=struct2d, iterations=iterations, border_value=0)
    else:  # '3d'
        struct3d = generate_binary_structure(3, connectivity)  # connectivity 1=6-nb, 3=26-nb
        eroded = binary_erosion(binmask, structure=struct3d, iterations=iterations, border_value=0)

    out = np.zeros_like(arr)
    out[eroded] = label
    e_img = sitk.GetImageFromArray(out.astype(arr.dtype))
    e_img.CopyInformation(mask_img)
    return e_img, int(binmask.sum()), int(eroded.sum())


def maybe_align_mask(image, mask):
    """If mask size != image, resample mask onto the image grid (nearest neighbour)."""
    if image.GetSize() != mask.GetSize():
        print(f"  [warn] mask size {mask.GetSize()} != image {image.GetSize()}; NN-resampling")
        mask = sitk.Resample(mask, image, sitk.Transform(), sitk.sitkNearestNeighbor, 0, mask.GetPixelID())
    return mask


def feature_items(result):
    """Yield real features from a pyradiomics result (drop diagnostics_ metadata)."""
    for k, v in result.items():
        if k.startswith("diagnostics_"):
            continue
        try:
            fv = float(v)
        except (TypeError, ValueError):
            continue
        yield k, fv


def main():
    ap = argparse.ArgumentParser(description="Eroded-VOI segmentation reproducibility extraction")
    ap.add_argument("--manifest", required=True, help="cases.csv (case_id,image,mask)")
    ap.add_argument("--out", default="eroded_voi_features.csv", help="output long-format CSV")
    ap.add_argument("--params", default=None, help="original PyRadiomics params .yaml (recommended)")
    ap.add_argument("--label", type=int, default=1, help="tumour label value in the mask (default 1)")
    ap.add_argument("--mode", choices=["3d", "2d"], default="3d",
                    help="3d=isotropic 3D erosion (default); 2d=per-slice 2D erosion (thick-slice CT)")
    ap.add_argument("--connectivity", type=int, default=1, choices=[1, 2, 3],
                    help="structuring-element connectivity: 1=face neighbours (mildest, default); 3=diagonal")
    ap.add_argument("--iterations", type=int, default=1, help="erosion iterations (default 1 = 1 voxel)")
    ap.add_argument("--min-voxels", type=int, default=10,
                    help="skip a case if eroded voxel count is below this (default 10)")
    args = ap.parse_args()

    ext = load_extractor(args.params)

    cases = []
    with open(args.manifest, newline="", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            cases.append((row["case_id"].strip(), row["image"].strip(), row["mask"].strip()))
    print(f"[manifest] {len(cases)} cases")

    rows = []
    skipped = []
    n_ok = 0

    for cid, img_path, msk_path in cases:
        try:
            image = sitk.ReadImage(img_path)
            mask = sitk.ReadImage(msk_path)
        except Exception as e:
            skipped.append((cid, f"read failed: {e}")); continue

        mask = maybe_align_mask(image, mask)
        marr = sitk.GetArrayFromImage(mask)
        lab = pick_label(marr, args.label)
        if lab is None:
            skipped.append((cid, "empty mask")); continue

        e_mask, n_orig, n_ero = erode_mask(mask, lab, args.mode, args.connectivity, args.iterations)
        if n_ero < args.min_voxels:
            skipped.append((cid, f"eroded voxels {n_ero} < {args.min_voxels} (lesion too small)")); continue

        try:
            res_o = ext.execute(image, mask, label=lab)
            res_e = ext.execute(image, e_mask, label=lab)
        except Exception as e:
            skipped.append((cid, f"extraction failed: {e}")); continue

        feats_o = dict(feature_items(res_o))
        feats_e = dict(feature_items(res_e))
        common = sorted(set(feats_o) & set(feats_e))
        for feat in common:
            rows.append((cid, feat, feats_o[feat], feats_e[feat]))
        n_ok += 1
        print(f"  [ok] {cid}: voxels {n_orig}->{n_ero}, features {len(common)}")

    with open(args.out, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["case_id", "feature", "original", "eroded"])
        w.writerows(rows)

    print(f"\n[done] ok {n_ok}, skipped {len(skipped)}")
    for cid, reason in skipped:
        print(f"   - skip {cid}: {reason}")
    print(f"[out] {args.out}  ({len(rows)} rows = cases x features)")


if __name__ == "__main__":
    main()
