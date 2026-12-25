"""
_grossmann.py
Reads the figure 2 source data of Grossmann et al. 2017 (eLife 6:e23421) for the external analyses.

Input  : DATA_ROOT/Grossmann2017/elife-23421-fig2-data1.xlsx (Moffitt), elife-23421-fig2-data2.xlsx (MAASTRO)
Deps   : pip install openpyxl
Notes  : JointAverage = GLCM sum average / 2. Reported intensities carry an offset of 1024; a reported mean above 1300
         is treated as a double offset. This affects mean, median, and minimum attenuation, not JointAverage.
"""
import os

import numpy as np
import openpyxl
import pandas as pd

from _common import DATA_ROOT

FILES = {"Moffitt": "elife-23421-fig2-data1.xlsx", "MAASTRO": "elife-23421-fig2-data2.xlsx"}
LIKELY_SOLID_HU = -226   # median attenuation; Youden threshold for pure-solid tumours in the main imaging cohort


def _table(ws):
    rows = list(ws.iter_rows(values_only=True))
    return pd.DataFrame(rows[1:], columns=["id"] + [str(v) for v in rows[0][1:]]).set_index("id")


def load(cohort):
    """Adenocarcinomas only: CT features, expression (Entrez gene x patient), clinical table."""
    wb = openpyxl.load_workbook(os.path.join(DATA_ROOT, "Grossmann2017", FILES[cohort]), read_only=True)
    im, ex, cl = (_table(wb[s]) for s in ("imaging", "expression", "clinical"))
    im.columns = [c.replace("imaging.radiomics.", "") for c in im.columns]
    ex = ex.astype(float)
    ex.index = [i.replace("geneid.", "") for i in ex.index]
    ids = [i for i in cl.index[cl["clinical.histology.curated"] == "adeno"] if i in im.index and i in ex.columns]
    im = im.loc[ids]
    raw_mean = im.Stats_mean.astype(float)
    offset = 1024 * (1 + (raw_mean > 1300))
    F = pd.DataFrame({"JA": im.GLCM_sumAvg.astype(float) / 2, "VOL": im.Shape_volume.astype(float),
                      "Mean": raw_mean - offset, "Median": im.Stats_median.astype(float) - offset,
                      "Min": im.Stats_min.astype(float) - offset, "double_offset": raw_mean > 1300}, index=ids)
    F["log_volume"] = np.log(F.VOL)
    return F, ex[ids], cl.loc[ids]
