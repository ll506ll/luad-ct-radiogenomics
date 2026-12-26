"""
08d_prepare_internal_survival.py
Survival arm - survival table of the internal cohort (NSCLC-Radiogenomics), read by 08a

score = locked density score, (JointAverage - 32.44) / 8.91; event = 1 for death; time = days from CT to death or to the
date last known alive (dates as shifted in the public clinical table).

Input  : results/modeling_table_88.csv; NSCLC-Radiogenomics clinical CSV (DATA_SOURCES.md, #NSCLC-Radiogenomics)
Output : results/surv_internal88.csv (id, score, time, event; 88 patients, 28 events)
Deps   : pip install pandas
Run    : python code/08d_prepare_internal_survival.py   (from the repository root; set DATA_ROOT below or as an
         environment variable). Copy the output to DATA_ROOT/NSCLC-Radiogenomics/ for 08a.
"""
import os

import pandas as pd

DATA_ROOT = os.environ.get("DATA_ROOT", "SET_ME")
CLINICAL = os.path.join(DATA_ROOT, "NSCLC-Radiogenomics",
                        "NSCLCR01Radiogenomic_DATA_LABELS_2018-05-22_1500-shifted.csv")

m = pd.read_csv("results/modeling_table_88.csv", encoding="utf-8-sig")[["PatientID", "original_glcm_JointAverage"]]
c = pd.read_csv(CLINICAL, encoding="utf-8-sig")
c.columns = [x.strip() for x in c.columns]
d = m.merge(c, left_on="PatientID", right_on="Case ID", validate="1:1")
date = {k: pd.to_datetime(d[k], format="%m/%d/%Y", errors="coerce")
        for k in ("CT Date", "Date of Death", "Date of Last Known Alive")}
event = (d["Survival Status"].str.strip() == "Dead").astype(int)
end = date["Date of Death"].where(event == 1, date["Date of Last Known Alive"])
out = pd.DataFrame({"id": d.PatientID, "score": ((d.original_glcm_JointAverage - 32.44) / 8.91).round(6),
                    "time": (end - date["CT Date"]).dt.days, "event": event})
assert len(out) == 88 and out.time.gt(0).all() and out.event.sum() == 28
out.to_csv("results/surv_internal88.csv", index=False)
print(f"{len(out)} patients, {out.event.sum()} events, time {out.time.min()}-{out.time.max()} days")
