"""Survey-weighted estimates for NHANES with Taylor-series (linearization) variance.

Strata SDMVSTRA and primary sampling units SDMVPSU define the design; PSUs are treated as sampled with replacement
within strata, which is the variance method CDC recommends for NHANES. Domain (subgroup) estimates keep every PSU of
the analytic sample, with zero contributions from people outside the domain, so that subgroup standard errors are
not understated. Degrees of freedom are the number of PSUs minus the number of strata.
"""
import numpy as np
import pandas as pd
from scipy import stats


def _taylor(full, infl_index, infl):
    """Variance of a total of influence values (indexed like full) over the design of `full`."""
    z = pd.Series(0.0, index=full.index)
    z.loc[infl_index] = infl
    g = pd.DataFrame({"h": full.SDMVSTRA.values, "p": full.SDMVPSU.values, "z": z.values}).groupby(["h", "p"]).z.sum()
    var, n_psu = 0.0, 0
    for _, gh in g.groupby(level=0):
        nh = len(gh)
        if nh > 1:
            var += nh / (nh - 1) * float(((gh - gh.mean()) ** 2).sum())
        n_psu += nh
    df = n_psu - g.index.get_level_values(0).nunique()
    return var, df


def design_matrix(b, categorical=("RIDRETH1", "SDDSRVYR")):
    """Age as a cubic (centered at 50, per 20 years), female sex, and dummies for race/ethnicity and survey cycle."""
    X = pd.DataFrame(index=b.index)
    X["const"] = 1.0
    a = (b.RIDAGEYR.astype(float) - 50) / 20
    X["a1"], X["a2"], X["a3"] = a, a ** 2, a ** 3
    X["female"] = (b.RIAGENDR == 2).astype(float)
    for v in categorical:
        X = X.join(pd.get_dummies(b[v].astype(int), prefix=v, drop_first=True, dtype=float))
    keep = (X.std() > 0) | (X.columns == "const")
    return X.loc[:, keep]


def svyreg(full, domain, expo, y):
    """Weighted least squares of y on expo plus the adjustment set, within domain (boolean Series on full.index).

    Returns the coefficient of expo with its Taylor-linearized standard error, t-based 95% CI and two-sided P."""
    b = full[domain].dropna(subset=[expo, y, "RIDAGEYR", "RIAGENDR", "RIDRETH1"])
    X = design_matrix(b)
    X.insert(0, "expo", b[expo].astype(float))
    Xm, w, yy = X.to_numpy(float), b.wt.to_numpy(float), b[y].to_numpy(float)
    Ainv = np.linalg.pinv(Xm.T @ (w[:, None] * Xm))
    beta = Ainv @ (Xm.T @ (w * yy))
    infl = (Xm @ Ainv)[:, 0] * w * (yy - Xm @ beta)
    var, df = _taylor(full, b.index, infl)
    se = float(np.sqrt(var))
    tq = stats.t.ppf(0.975, df)
    est = float(beta[0])
    return dict(n=int(len(b)), n_pos=float(b[expo].sum()), beta=est, se=se, df=int(df), lo=est - tq * se,
                hi=est + tq * se, p=float(2 * stats.t.sf(abs(est / se), df)))


def svymean(full, domain, y):
    """Weighted mean of y within domain (a ratio estimator) with Taylor-linearized SE and t-based 95% CI."""
    b = full[domain].dropna(subset=[y])
    w, yy = b.wt.to_numpy(float), b[y].to_numpy(float)
    W = w.sum()
    m = float((w * yy).sum() / W)
    var, df = _taylor(full, b.index, w * (yy - m) / W)
    se = float(np.sqrt(var))
    tq = stats.t.ppf(0.975, df)
    return dict(n=int(len(b)), mean=m, se=se, df=int(df), lo=m - tq * se, hi=m + tq * se)
