"""
_common.py
Helper functions shared by the Python scripts in code/additional/.

Paths : run every script from the repository root. Inputs are read from results/ and, for source data, from
        DATA_ROOT (environment variable, or edit the placeholder below). Outputs go to results/additional/.
Deps  : pip install numpy pandas scipy
"""
import os

import numpy as np
import pandas as pd
from scipy import optimize, stats

DATA_ROOT = os.environ.get("DATA_ROOT", "SET_ME")   # local directory holding the datasets in DATA_SOURCES.md
RESULTS = "results"
OUT = os.path.join(RESULTS, "additional")
os.makedirs(OUT, exist_ok=True)

CLINICAL = os.path.join(DATA_ROOT, "NSCLC-Radiogenomics",
                        "NSCLCR01Radiogenomic_DATA_LABELS_2018-05-22_1500-shifted.csv")
JA = "original_glcm_JointAverage"
SHARP = {"LUNG", "BONE", "BONEPLUS", "B50f", "B70f", "I70f\\2", "FC52", "YB"}
# study or series descriptions that state an unenhanced scan, used only where Contrast/Bolus Agent is empty
UNENHANCED = r"W/O|NON.?CON|\bWO\b"
GG_LEVELS = {"0%": 0, ">0 - 25%": 1, "25 - 50%": 2, "50 - 75%": 3, "75 - < 100%": 4, "100%": 5}


def load_clinical():
    c = pd.read_csv(CLINICAL, encoding="utf-8-sig")
    c.columns = [x.strip() for x in c.columns]
    return c


def load_imaging_cohort():
    """One row per patient (n = 88): features, state, kernel of the segmented series, clinical data, proliferation."""
    m = pd.read_csv(f"{RESULTS}/modeling_table_88.csv", encoding="utf-8-sig")
    s = pd.read_csv(f"{RESULTS}/seg_referenced_ct_params.csv")[["PatientID", "ConvolutionKernel"]]
    p = pd.read_csv(f"{RESULTS}/imaging_proliferation_perTumor.csv")[["id", "prolif_meta", "MKI67_z", "VOL"]]
    c = load_clinical()[["Case ID", "%GG", "Gender", "Days between CT and surgery"]]
    d = (m.merge(s, on="PatientID", validate="1:1")
          .merge(p, left_on="PatientID", right_on="id", validate="1:1")
          .merge(c, left_on="PatientID", right_on="Case ID", validate="1:1").copy())
    assert len(d) == 88
    d["JA"] = d[JA]
    for short, name in {"Mean": "Mean", "Median": "Median", "P10": "10Percentile", "P90": "90Percentile",
                        "Min": "Minimum"}.items():
        d[short] = d[f"original_firstorder_{name}"]
    d["log_volume"] = np.log(d["original_shape_MeshVolume"])
    d["gg"] = d["%GG"].str.strip().map(GG_LEVELS)
    d["sharp"] = d.ConvolutionKernel.isin(SHARP).astype(float)
    d["sharp_wide"] = d.ConvolutionKernel.isin(SHARP | {"B45f", "C"}).astype(float)   # B45f and C also sharp
    d["family"] = d.ConvolutionKernel.map(
        lambda k: "LUNG" if k == "LUNG" else "BONE" if k.startswith("BONE") else "STANDARD" if k == "STANDARD" else "other")
    for f in ("LUNG", "BONE", "other"):
        d[f"fam_{f}"] = (d.family == f).astype(float)
    d["male"] = (d.Gender == "Male").astype(float)
    h = pd.read_csv(f"{RESULTS}/ct_series_headers_88.csv", encoding="utf-8-sig").set_index("PatientID")
    # intravenous iodinated contrast: 1 yes, 0 no, NaN unknown; each distinct entry of the DICOM field was read by hand
    iv = h.contrast_agent.map(pd.read_csv(f"{RESULTS}/contrast_agent_mapping.csv").set_index("contrast_agent").iv_iodinated)
    said_no = (h.study_desc.fillna("") + " " + h.series_desc.fillna("")).str.contains(UNENHANCED, case=False)
    iv[h.contrast_agent.isna() & said_no] = 0
    d["contrast"] = d.PatientID.map(iv).astype(float)
    d["contrast_unknown"] = d.contrast.isna().astype(float)
    d["contrast_yes"] = (d.contrast == 1).astype(float)
    d["interval"] = pd.to_numeric(d["Days between CT and surgery"], errors="coerce")
    d["y"] = (d.label == "DepHigh").astype(int)
    return d


def primary(d):
    """The 84 tumours with a proliferation-high or TRU label."""
    return d[d.include_primary].copy()


def fit_logistic(D, cols):
    """Maximum-likelihood logistic regression on standardised predictors: log-likelihood, coefficients, SEs."""
    y = D.y.values
    X = np.ones((len(D), 1))
    if cols:
        Z = D[cols].astype(float).values
        X = np.c_[X, (Z - Z.mean(0)) / Z.std(0, ddof=1)]
    b = np.zeros(X.shape[1])
    for _ in range(100):
        q = 1 / (1 + np.exp(-X @ b))
        step = np.linalg.solve(X.T @ (X * (q * (1 - q))[:, None]), X.T @ (y - q))
        b += step
        if abs(step).max() < 1e-10:
            break
    q = 1 / (1 + np.exp(-X @ b))
    ll = (y * np.log(q) + (1 - y) * np.log(1 - q)).sum()
    return ll, b, np.sqrt(np.diag(np.linalg.inv(X.T @ (X * (q * (1 - q))[:, None]))))


def profile_interval(D, base, add):
    """Profile-likelihood 95% CI of the log odds ratio per SD of `add`; NaN where a limit is not reached."""
    y, Z = D.y.values, D[base + [add]].astype(float).values
    Z = (Z - Z.mean(0)) / Z.std(0, ddof=1)
    l1, b, _ = fit_logistic(D, base + [add])

    def excess(beta):                              # 2 * (maximum - profile log-likelihood) - critical value
        def nll(w):
            eta = w[0] + Z[:, :-1] @ w[1:] + beta * Z[:, -1]
            return (np.logaddexp(0, eta) - y * eta).sum()
        return 2 * (l1 + optimize.minimize(nll, b[:-1], method="BFGS").fun) - stats.chi2.ppf(0.95, 1)

    limits = []
    for sign in (-1, 1):
        inner = 0
        while inner < 15 and excess(b[-1] + sign * (inner + 0.25)) < 0:
            inner += 0.25
        ends = sorted((b[-1] + sign * inner, b[-1] + sign * (inner + 0.25)))
        limits.append(optimize.brentq(excess, *ends) if inner < 15 else np.nan)
    return limits


def lrt(D, base, add, interval="profile"):
    """Likelihood-ratio test for adding one predictor to a logistic model; odds ratio per SD with 95% CI.

    interval: "profile" (profile likelihood, consistent with the test) or "wald".
    """
    l0 = fit_logistic(D, base)[0]
    l1, b, se = fit_logistic(D, base + [add])
    chi2 = 2 * (l1 - l0)
    lo, hi = profile_interval(D, base, add) if interval == "profile" else (b[-1] - 1.96 * se[-1], b[-1] + 1.96 * se[-1])
    return dict(n=len(D), positive=int(D.y.sum()), adjusted_for=" + ".join(base) or "none", feature=add, chi2=chi2,
                p=stats.chi2.sf(chi2, 1), OR=np.exp(b[-1]), lo=np.exp(lo), hi=np.exp(hi))


def partial_spearman(D, x, y, covariates=()):
    """Partial Spearman correlation (rank-based; t test with n - 2 - k degrees of freedom): n, rho, p."""
    D = D[[x, y, *covariates]].astype(float).dropna()
    inv = np.linalg.inv(D.rank().corr().values)
    rho = -inv[0, 1] / np.sqrt(inv[0, 0] * inv[1, 1])
    df = len(D) - 2 - len(covariates)
    return len(D), rho, 2 * stats.t.sf(abs(rho * np.sqrt(df / (1 - rho ** 2))), df)


def auroc(y, score):
    r = stats.rankdata(score)
    y = np.asarray(y)
    n1, n0 = y.sum(), len(y) - y.sum()
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
