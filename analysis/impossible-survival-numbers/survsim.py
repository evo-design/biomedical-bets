"""Survival arithmetic used by the simulation and the unit tests: simulated arms, Kaplan-Meier (KM) estimates with
Greenwood variance and five interval types, KM medians with band-based intervals, a Cox fit for one binary
covariate (Breslow or Efron ties, optional strata) with Wald and profile-likelihood intervals, rounding as printed,
and synthetic records in the ClinicalTrials.gov API v2 layout so that the screen runs end to end on them.
"""
import math

import numpy as np
from scipy.optimize import brentq
from scipy.stats import norm

DAYS_PER_MONTH = 30.4375
LANDMARKS_M = [6, 12, 18, 24, 36]
CI_KINDS = ("plain", "log", "loglog", "logit", "asin")


# ------------------------------------------------------------------------------------------------ data
def simulate_arm(rng, n, median_os_m=12.0, median_prog_m=6.0, dropout_per_year=0.0, cutoff_m=36.0, accrual_m=24.0,
                 hr=1.0):
    """One arm: exponential death and progression times, uniform accrual, administrative censoring at the cutoff,
    exponential dropout; times in whole days (at least 1). Returns OS and PFS (time, event) pairs."""
    lam_d = math.log(2) / (median_os_m * DAYS_PER_MONTH) * hr
    lam_p = math.log(2) / (median_prog_m * DAYS_PER_MONTH) * hr
    t_death = rng.exponential(1 / lam_d, n)
    t_prog = rng.exponential(1 / lam_p, n)
    entry = rng.uniform(0, accrual_m * DAYS_PER_MONTH, n)
    admin = cutoff_m * DAYS_PER_MONTH - entry
    drop = rng.exponential(365.25 / dropout_per_year, n) if dropout_per_year > 0 else np.full(n, np.inf)
    cens = np.minimum(admin, drop)
    os_t = np.maximum(np.ceil(np.minimum(t_death, cens)), 1.0)
    os_e = (t_death <= cens).astype(int)
    pfs_true = np.minimum(t_death, t_prog)
    pfs_t = np.maximum(np.ceil(np.minimum(pfs_true, cens)), 1.0)
    pfs_e = (pfs_true <= cens).astype(int)
    return (os_t, os_e), (pfs_t, pfs_e)


# ------------------------------------------------------------------------------------------------ Kaplan-Meier
def km_fit(time, event):
    """Distinct event times, S just after each, and Greenwood's cumulative sum. Censored at t are at risk at t."""
    ut = np.unique(time[event == 1])
    if len(ut) == 0:
        return ut, np.array([]), np.array([])
    n_risk = np.array([(time >= t).sum() for t in ut], dtype=float)
    d = np.array([((time == t) & (event == 1)).sum() for t in ut], dtype=float)
    s = np.cumprod(1 - d / n_risk)
    with np.errstate(divide="ignore", invalid="ignore"):
        gw = np.cumsum(np.where(n_risk - d > 0, d / (n_risk * (n_risk - d)), np.inf))
    return ut, s, gw


def km_at(fit, t):
    ut, s, gw = fit
    i = np.searchsorted(ut, t, side="right") - 1
    if i < 0:
        return 1.0, 0.0
    return float(s[i]), float(gw[i])


def km_ci(s, gw, kind, z):
    """Interval for S from Greenwood's sum gw under one of five transformations (R survival conventions)."""
    if s <= 0 or s >= 1 or not np.isfinite(gw):
        return s, s
    se_log = math.sqrt(gw)
    se = s * se_log
    if kind == "plain":
        return max(0.0, s - z * se), min(1.0, s + z * se)
    if kind == "log":
        return s * math.exp(-z * se_log), min(1.0, s * math.exp(z * se_log))
    if kind == "loglog":
        a = z * se_log / abs(math.log(s))
        return s ** math.exp(a), s ** math.exp(-a)
    if kind == "logit":
        lg = math.log(s / (1 - s))
        w = z * se_log / (1 - s)
        return 1 / (1 + math.exp(-(lg - w))), 1 / (1 + math.exp(-(lg + w)))
    if kind == "asin":
        a = math.asin(math.sqrt(s))
        w = 0.5 * z * se_log * math.sqrt(s / (1 - s))
        return math.sin(max(0.0, a - w)) ** 2, math.sin(min(math.pi / 2, a + w)) ** 2
    raise ValueError(kind)


def km_median(fit, curve=None):
    ut, s, _ = fit
    c = s if curve is None else curve
    idx = np.where(c <= 0.5 + 1e-12)[0]
    return float(ut[idx[0]]) if len(idx) else None


def median_ci(fit, z, kind="loglog"):
    """Band-based interval: the median of the lower and of the upper pointwise confidence curves."""
    ut, s, gw = fit
    lo_c, hi_c = [], []
    for si, g in zip(s, gw):
        lo, hi = km_ci(si, g, kind, z) if 0 < si < 1 else (si, si)
        lo_c.append(lo)
        hi_c.append(hi)
    return km_median(fit, np.array(lo_c)), km_median(fit, np.array(hi_c))


# ------------------------------------------------------------------------------------------------ Cox
def _cox_terms(beta, time, event, x, strata, ties):
    ll, u, info = 0.0, 0.0, 0.0
    for sv in np.unique(strata):
        m = strata == sv
        t, e, xx = time[m], event[m], x[m]
        w = np.exp(beta * xx)
        for ut in np.unique(t[e == 1]):
            risk = t >= ut
            dead = (t == ut) & (e == 1)
            d = int(dead.sum())
            s0, s1 = w[risk].sum(), (w * xx)[risk].sum()
            ll += beta * xx[dead].sum()
            u += xx[dead].sum()
            if ties == "breslow":
                p = s1 / s0
                ll -= d * math.log(s0)
                u -= d * p
                info += d * p * (1 - p)
            else:
                ds0, ds1 = w[dead].sum(), (w * xx)[dead].sum()
                for k in range(d):
                    a0, a1 = s0 - k / d * ds0, s1 - k / d * ds1
                    p = a1 / a0
                    ll -= math.log(a0)
                    u -= p
                    info += p * (1 - p)
    return ll, u, info


def cox_fit(time, event, x, strata=None, ties="efron"):
    """Newton-Raphson for one binary covariate. Returns (beta, model-based SE), or (nan, nan) if the estimate does
    not exist (monotone likelihood: the fit runs off to infinity) or the information is zero."""
    strata = np.zeros(len(time), int) if strata is None else strata
    beta = 0.0
    for _ in range(100):
        _, u, info = _cox_terms(beta, time, event, x, strata, ties)
        if not (info > 1e-12) or abs(beta) > 15:
            return float("nan"), float("nan")
        step = max(min(u / info, 2.0), -2.0)
        beta += step
        if abs(step) < 1e-10:
            break
    else:
        return float("nan"), float("nan")
    _, u, info = _cox_terms(beta, time, event, x, strata, ties)
    if not (info > 1e-12):
        return float("nan"), float("nan")
    return beta, math.sqrt(1 / info)


def cox_profile_ci(beta, se, time, event, x, z, strata=None, ties="efron"):
    strata = np.zeros(len(time), int) if strata is None else strata
    l0 = _cox_terms(beta, time, event, x, strata, ties)[0]
    f = lambda b: 2 * (l0 - _cox_terms(b, time, event, x, strata, ties)[0]) - z * z
    return brentq(f, beta - 12 * se, beta, xtol=1e-10), brentq(f, beta, beta + 12 * se, xtol=1e-10)


# ------------------------------------------------------------------------------------------------ printing
def rnd(x, dec):
    """Round half away from zero and format with dec decimals, as a registry entry would be printed."""
    q = 10 ** dec
    v = math.floor(abs(x) * q + 0.5) / q * (1 if x >= 0 else -1)
    return f"{v:.{dec}f}"


def rate_measure(title, unit, groups, landmarks, cells, level=95):
    """cells[g][j] = (value, lower, upper) strings for group g at landmark j (None to omit)."""
    classes = []
    for j, lab in enumerate(landmarks):
        ms = []
        for g in groups:
            c = cells[g][j]
            if c is not None:
                ms.append(dict(groupId=g, value=c[0], lowerLimit=c[1], upperLimit=c[2]))
        if ms:
            classes.append(dict(title=lab, categories=[dict(measurements=ms)]))
    return dict(type="SECONDARY", title=title, paramType="NUMBER", dispersionType=f"{level}% Confidence Interval",
                unitOfMeasure=unit, groups=[dict(id=g, title=f"Arm {g}") for g in groups], classes=classes)


def median_measure(title, groups, cells, analyses=(), level=95):
    ms = [dict(groupId=g, value=cells[g][0], lowerLimit=cells[g][1], upperLimit=cells[g][2]) for g in groups]
    return dict(type="SECONDARY", title=title, paramType="MEDIAN", dispersionType=f"{level}% Confidence Interval",
                unitOfMeasure="months", groups=[dict(id=g, title=f"Arm {g}") for g in groups],
                classes=[dict(categories=[dict(measurements=ms)])], analyses=list(analyses))


def hr_analysis(groups, h, l, u, level=95):
    return dict(groupIds=list(groups), paramType="Hazard Ratio (HR)", paramValue=h, ciLowerLimit=l, ciUpperLimit=u,
                ciPctValue=str(level), ciNumSides="TWO_SIDED", statisticalMethod="Regression, Cox")


def make_record(nct, measures, ns):
    """A synthetic record; ns[g] is the printed N of group g in every measure."""
    for om in measures:
        om["denoms"] = [dict(units="Participants", counts=[dict(groupId=g["id"], value=str(ns[g["id"]]))
                                                           for g in om["groups"]])]
    return dict(protocolSection=dict(identificationModule=dict(nctId=nct),
                                     designModule=dict(enrollmentInfo=dict(count=sum(ns.values())))),
                resultsSection=dict(outcomeMeasuresModule=dict(outcomeMeasures=measures)), hasResults=True)


def z95():
    return float(norm.ppf(0.975))
