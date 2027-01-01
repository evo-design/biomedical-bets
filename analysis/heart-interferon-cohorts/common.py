"""Shared paths, gene sets and statistics for the heart-interferon-cohorts analysis.

Effect size. For each cohort, the ISG score (mean log expression of the 12 genes below) is regressed on failing status
plus the per-sample median and interquartile range of all genes (a guard against sample-wide intensity or library
differences). d_QC = t(failing) * sqrt(1/n1 + 1/n0), the standardized mean difference implied by that t statistic.
Its sampling variance is v = 1/n1 + 1/n0 + d^2 / (2 (n1 + n0)).

Pools are DerSimonian-Laird random-effects means. Meta-regression uses REML tau2 with Knapp-Hartung tests.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA  # noqa: E402,F401

SLUG = "heart-interferon-cohorts"
GEO = DATA / SLUG / "geo"
HERE = REPO / "analysis" / SLUG
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

ISG = ["MX1", "MX2", "OAS1", "OAS2", "OASL", "EPSTI1", "IFI44", "IFI44L", "ISG15", "IFIT1", "RSAD2", "IFIT3"]
IMM = ["PTPRC", "CD14", "CD68", "CD163", "TYROBP", "FCER1G", "C1QB", "LAPTM5"]      # immune (mostly myeloid) markers
END = ["PECAM1", "VWF", "CDH5", "CLDN5", "EMCN", "TIE1", "ESAM"]                    # endothelial markers
GC = ["FKBP5", "TSC22D3", "ZBTB16", "PER1", "KLF9", "DDIT4"]                         # glucocorticoid-response genes
POS = ["NPPA", "NPPB", "MYH6"]                                                      # heart-failure positive controls
SETS = {"isg": (ISG, 8), "imm": (IMM, 4), "endo": (END, 4), "gc": (GC, 3)}       # gene set, minimum genes present

PENN = ["GSE141910", "GSE57338", "GSE5406"]
SEED = 20261224


def var_d(d, n1, n0):
    d, n1, n0 = (np.asarray(x, float) for x in (d, n1, n0))
    return 1 / n1 + 1 / n0 + d ** 2 / (2 * (n1 + n0))


def ols_t(y, cols):
    """t statistic and p value of the first covariate in cols (intercept added). Residual degrees of freedom use the
    rank of the design, so that a constant covariate (for example a sample median of 0 in every sample of a sparse
    FPKM table) costs no degree of freedom."""
    X = np.column_stack([np.ones(len(y))] + list(cols))
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ b
    dof = len(y) - np.linalg.matrix_rank(X)
    cov = (r @ r / dof) * np.linalg.pinv(X.T @ X)
    t = b[1] / np.sqrt(cov[1, 1])
    return float(t), float(2 * stats.t.sf(abs(t), dof))


def d_qc(y, hf, s_med, s_iqr, extra=()):
    hf = np.asarray(hf, float)
    n1, n0 = hf.sum(), (1 - hf).sum()
    t, p = ols_t(np.asarray(y, float), [hf, s_med, s_iqr, *extra])
    return t * np.sqrt(1 / n1 + 1 / n0), p


def d_raw(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    sp = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    return (a.mean() - b.mean()) / sp


def dl_pool(d, v):
    """DerSimonian-Laird random-effects pool with Wald CI, Hartung-Knapp CI and 95% prediction interval."""
    d, v = np.asarray(d, float), np.asarray(v, float)
    k = len(d)
    w = 1 / v
    fe = np.sum(w * d) / np.sum(w)
    Q = float(np.sum(w * (d - fe) ** 2))
    C = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    t2 = max(0.0, (Q - (k - 1)) / C) if k > 1 else 0.0
    wr = 1 / (v + t2)
    m = float(np.sum(wr * d) / np.sum(wr))
    se = float(np.sqrt(1 / np.sum(wr)))
    out = dict(k=k, d=m, se=se, lo=m - 1.96 * se, hi=m + 1.96 * se, p=float(2 * stats.norm.sf(abs(m / se))),
               Q=Q, p_het=float(stats.chi2.sf(Q, k - 1)) if k > 1 else np.nan,
               I2=float(max(0.0, (Q - (k - 1)) / Q) * 100) if Q > 0 else 0.0, tau2=float(t2), tau=float(np.sqrt(t2)))
    if k > 2:
        q = float(np.sum(wr * (d - m) ** 2) / (k - 1))
        se_hk = np.sqrt(q / np.sum(wr))
        tc = stats.t.ppf(0.975, k - 1)
        out.update(hk_lo=m - tc * se_hk, hk_hi=m + tc * se_hk, hk_p=float(2 * stats.t.sf(abs(m / se_hk), k - 1)))
        tp = stats.t.ppf(0.975, k - 2)
        out.update(pi_lo=m - tp * np.sqrt(t2 + se ** 2), pi_hi=m + tp * np.sqrt(t2 + se ** 2))
    return out


def diff_test(a, b):
    """Two independent pooled estimates: difference and two-sided normal p."""
    z = (a["d"] - b["d"]) / np.sqrt(a["se"] ** 2 + b["se"] ** 2)
    return float(a["d"] - b["d"]), float(2 * stats.norm.sf(abs(z)))


def diff_test_t(a, b):
    """Small-sample version of diff_test: the same statistic referred to a t distribution with Welch-Satterthwaite
    degrees of freedom, taking k - 1 degrees of freedom for each pooled mean."""
    va, vb = a["se"] ** 2, b["se"] ** 2
    df = (va + vb) ** 2 / (va ** 2 / (a["k"] - 1) + vb ** 2 / (b["k"] - 1))
    t = (a["d"] - b["d"]) / np.sqrt(va + vb)
    return float(a["d"] - b["d"]), float(2 * stats.t.sf(abs(t), df)), float(df)


# ---------------------------------------------------------------- REML meta-regression with Knapp-Hartung tests
def _fit_wls(y, v, X, tau2):
    w = 1 / (v + tau2)
    XtW = X.T * w
    Ainv = np.linalg.pinv(XtW @ X)
    b = Ainv @ (XtW @ y)
    return b, Ainv, w, y - X @ b


def reml_tau2(y, v, X):
    def nll(t2):
        b, Ainv, w, r = _fit_wls(y, v, X, t2)
        _, logdetA = np.linalg.slogdet(np.linalg.pinv(Ainv))
        return 0.5 * (np.sum(np.log(v + t2)) + logdetA + np.sum(w * r ** 2))
    t2 = optimize.minimize_scalar(nll, bounds=(0, 20), method="bounded", options={"xatol": 1e-8}).x
    return 0.0 if nll(0.0) <= nll(t2) else float(t2)


def metareg(y, v, X, names):
    y, v, X = np.asarray(y, float), np.asarray(v, float), np.asarray(X, float)
    k, p = X.shape
    t2 = reml_tau2(y, v, X)
    b, Ainv, w, r = _fit_wls(y, v, X, t2)
    s2 = max(np.sum(w * r ** 2) / (k - p), 1e-12)          # Knapp-Hartung scale
    se = np.sqrt(np.diag(Ainv) * s2)
    t = b / se
    pv = 2 * stats.t.sf(np.abs(t), k - p)
    if p > 1:
        V = Ainv[1:, 1:] * s2
        F = float(b[1:] @ np.linalg.pinv(V) @ b[1:]) / (p - 1)
        pF = float(stats.f.sf(F, p - 1, k - p))
    else:
        F, pF = np.nan, np.nan
    W = np.diag(1 / v)
    P = W - W @ X @ np.linalg.pinv(X.T @ W @ X) @ X.T @ W
    I2 = 100 * t2 / (t2 + (k - p) / np.trace(P))
    return dict(k=k, p=p, tau2=t2, I2_res=float(I2), F=F, F_p=pF,
                coef={n: dict(b=float(b[i]), se=float(se[i]), p=float(pv[i])) for i, n in enumerate(names)})


def r2_vs_null(y, v, X, names):
    """Moderator model, the intercept-only model, and R2 = 1 - tau2_model / tau2_null (floored at 0)."""
    null = metareg(y, v, X[:, :1], ["intercept"])
    fit = metareg(y, v, X, names)
    fit["tau2_null"] = null["tau2"]
    fit["I2_null"] = null["I2_res"]
    fit["R2"] = max(0.0, 1 - fit["tau2"] / null["tau2"]) * 100 if null["tau2"] > 0 else 0.0
    return fit


def write_json(obj, path):
    Path(path).write_text(json.dumps(obj, indent=1, sort_keys=True, default=float) + "\n")


def save_tsv(df, path):
    df.to_csv(path, sep="\t", index=False, float_format="%.6g", lineterminator="\n")
