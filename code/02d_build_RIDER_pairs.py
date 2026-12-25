# -*- coding: utf-8 -*-
"""
build_RIDER_pairs_2a_final2.py   (suggested repo path: preprocessing/build_RIDER_pairs.py)

RIDER step 2a (final): build test/retest pairs using the description-based
TEST/RETEST labels.

Date-based anchoring is abandoned: TCIA's repackaging date (20230524) contaminates
it. Instead use the RIDER authors' original labels: only SEG objects whose
description contains TEST or RETEST (the 9328.50.1 batch) are kept, mapping
TEST -> test and RETEST -> retest. This makes the source fully consistent with
zero date conflicts.

For each labeled SEG, the referenced CT is checked live to confirm it is a
1.25mm LUNG-kernel series (nothing assumed).

The script runs in inventory mode first: it prints, per subject, how many
TEST/RETEST objects exist, whether their referenced CT is 1.25mm-LUNG, and how
many subjects can be paired. It then writes the pairs for the pairable subjects.

Input  : RIDER_local_CT.csv / RIDER_local_SEG.csv  (from the RIDER local-indexing step)
Output : RIDER_label_seg_inventory.csv
         RIDER_pairs_LUNG_final2.csv  -> feeds icc_prefilter.py (step 2b)
Role   : preprocessing for the RIDER test-retest reproducibility cohort.

Dependencies: pip install pydicom pandas
Run         : python build_RIDER_pairs_2a_final2.py
"""

import os, sys, re
import pandas as pd
pd.set_option("display.width", 240); pd.set_option("display.max_columns", 60)
pd.set_option("display.max_rows", 400)

CT_CSV, SEG_CSV = "RIDER_local_CT.csv", "RIDER_local_SEG.csv"
for f in (CT_CSV, SEG_CSV):
    if not os.path.exists(f):
        sys.exit(f"{f} not found; run step 1 first")

ct  = pd.read_csv(CT_CSV)
seg = pd.read_csv(SEG_CSV)
ct["SliceThickness"] = pd.to_numeric(ct["SliceThickness"], errors="coerce")
if "Modality" not in seg.columns:
    seg["Modality"] = None

# Map CT SeriesInstanceUID -> its row (thickness, kernel, dir, n_files, PatientID)
ctinfo = {r["SeriesInstanceUID"]: r for _, r in ct.iterrows()}

def label_of(desc):
    # Read TEST / RETEST from the SEG description.
    d = str(desc)
    if re.search(r"retest", d, re.I): return "RETEST"
    if re.search(r"\btest\b|_test", d, re.I): return "TEST"
    return None

# Keep only SEG objects whose description carries TEST/RETEST
# (drop QIN / RTSTRUCT / unlabeled).
seg["label"] = seg["SeriesDescription"].map(label_of)
seg_lab = seg[(seg["label"].notna()) &
              (seg["Modality"].astype(str) == "SEG") &
              (~seg["SeriesDescription"].astype(str).str.contains("qin", case=False, na=False))].copy()
print(f"SEG with TEST/RETEST labels: {len(seg_lab)}")

# Expand: each labeled SEG -> the CT it references, look up thickness/kernel.
inv = []
for _, s in seg_lab.iterrows():
    for u in str(s.get("ref_CT_SeriesUID") or "").split(";"):
        if not u or u not in ctinfo:
            continue
        c = ctinfo[u]
        th = pd.to_numeric(c["SliceThickness"], errors="coerce")
        is_125L = (1.2 <= th <= 1.3) and (str(c["ConvolutionKernel"]) == "LUNG")
        inv.append({"PatientID": c["PatientID"], "label": s["label"],
                    "CT_uid": u, "thick": th, "kernel": c["ConvolutionKernel"],
                    "is_125_LUNG": is_125L, "CT_dir": c["dir"],
                    "CT_n_files": c["n_files"], "seg_dir": s["dir"]})
inv = pd.DataFrame(inv)
inv.to_csv("RIDER_label_seg_inventory.csv", index=False, encoding="utf-8-sig")

# Keep only those hitting 1.25mm-LUNG
good = inv[inv["is_125_LUNG"]].copy()
print(f"  of which the referenced CT is 1.25mm-LUNG: {len(good)}")

# ---- Inventory: per-subject TEST/RETEST counts (1.25mm-LUNG only) ----
print("\n=== Per-subject TEST / RETEST counts hitting 1.25mm-LUNG ===")
tab = good.groupby(["PatientID", "label"]).size().unstack(fill_value=0)
for lab in ["TEST", "RETEST"]:
    if lab not in tab.columns: tab[lab] = 0
tab["can_pair"] = (tab["TEST"] >= 1) & (tab["RETEST"] >= 1)
print(tab.to_string())
print(f"\nSubjects that can be paired (test+retest): {int(tab['can_pair'].sum())} / {len(tab)}")
print("Subjects missing a side:")
for pid, r in tab[~tab["can_pair"]].iterrows():
    print(f"   {pid}: TEST={r['TEST']}, RETEST={r['RETEST']}")

# ---- Write the pairs for pairable subjects ----
rows = []
for pid, r in tab[tab["can_pair"]].iterrows():
    for role, lab in [("test", "TEST"), ("retest", "RETEST")]:
        g = good[(good["PatientID"] == pid) & (good["label"] == lab)].iloc[0]
        rows.append({"PatientID": pid, "kernel": "LUNG", "role": role,
                     "label": lab, "CT_dir": g["CT_dir"], "CT_n_files": g["CT_n_files"],
                     "seg_dir": g["seg_dir"], "seg_modality": "SEG"})
pairs = pd.DataFrame(rows)
pairs.to_csv("RIDER_pairs_LUNG_final2.csv", index=False, encoding="utf-8-sig")
print(f"\nWrote RIDER_pairs_LUNG_final2.csv ({len(pairs)} rows, "
      f"{pairs['PatientID'].nunique() if len(pairs) else 0} subjects)")
