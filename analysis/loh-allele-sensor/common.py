"""Shared paths and estimators for loh-allele-sensor.

Per gene, the C57 allele UMIs a_c of cell c out of n_c = a_c + b_c allele-informative UMIs are modeled as
beta-binomial: a_c ~ Binomial(n_c, pi_c), pi_c ~ Beta(alpha, beta). pi_c is the cell's true allele fraction at the
level of transcription rate; binomial sampling absorbs capture and molecule-number noise in the measured cell. From
the fitted Beta distribution follow the fractions of cells whose allele ratio lies beyond 2:1 around the gene's typical
ratio, as a snapshot or after averaging through a first-order filter (a sensor that integrates over hours).
"""
import sys
from pathlib import Path

import numpy as np
from scipy import optimize, special, stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "loh-allele-sensor"
DL = DATA / SLUG / "dl"
WORK = DATA / SLUG / "work"
RES = HERE / "results"
LN2 = np.log(2.0)

# analysis parameters (all reported in cited_numbers.tsv as parameters)
Q = 0.01                 # a gene qualifies when at most 1% of cells lie beyond 2:1
M_CENTRAL = 2e5          # mRNA molecules per human cell (central value)
M_SENS = (1e5, 5e5)      # sensitivity values
TAU_F = {"I6": 6.0, "I24": 24.0}   # sensor integration times (h)
MIN_MEAN_N = 10.0        # minimum mean allele-informative UMIs per cell for an evaluable gene
MIN_CELLS5 = {"D1": 200, "D2": 60, "D3": 50, "D4": 77}   # cells with >= 5 allele-informative UMIs (D4 in proportion to size, 200 x 263/682; D2 and D3 set lower)
FIT_MIN_CELLS5 = 30      # genes with fewer such cells are not fitted
H1_TPM, H1_NTIS = 50.0, 10         # highly expressed: >= 50 TPM in >= 10 GTEx tissues (HPA v26)
H2_AFC = 1.3             # balanced: lead-eQTL allelic fold change <= 1.3 in every tissue where the gene is an eGene


def _collapse(a, b):
    ab = np.stack([a, b], axis=1)
    uniq, cnt = np.unique(ab, axis=0, return_counts=True)
    return uniq[:, 0].astype(float), uniq[:, 1].astype(float), cnt.astype(float)


def _bb_negll(theta, a, b, w):
    u, v = theta
    mu = special.expit(u)
    s = np.exp(v)
    al, be = mu * s, (1.0 - mu) * s
    ll = np.sum(w * (special.betaln(a + al, b + be) - special.betaln(al, be)))
    n = a + b
    dal = np.sum(w * (special.digamma(a + al) - special.digamma(n + s) - special.digamma(al) + special.digamma(s)))
    dbe = np.sum(w * (special.digamma(b + be) - special.digamma(n + s) - special.digamma(be) + special.digamma(s)))
    du = s * (dal - dbe) * mu * (1.0 - mu)
    dv = (mu * dal + (1.0 - mu) * dbe) * s
    return -ll, -np.array([du, dv])


def fit_bb(a, b):
    """Maximum-likelihood beta-binomial fit (multi-start). a, b: allele UMI counts of cells with n >= 1."""
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    if a.size == 0:
        raise ValueError("fit_bb called with no cells")
    A, B, W = _collapse(a, b)
    mu0 = min(max((a.sum() + 0.5) / (a.sum() + b.sum() + 1.0), 1e-4), 1 - 1e-4)
    best = None
    for s0 in (3.0, 30.0, 300.0, 3000.0):
        r = optimize.minimize(_bb_negll, x0=[special.logit(mu0), np.log(s0)], args=(A, B, W), jac=True,
                              method="L-BFGS-B", bounds=[(-12, 12), (np.log(1e-3), np.log(1e7))])
        if best is None or r.fun < best.fun:
            best = r
    mu = float(special.expit(best.x[0]))
    s = float(np.exp(best.x[1]))
    p0 = min(max(a.sum() / (a.sum() + b.sum()), 1e-12), 1 - 1e-12)
    ll_bin = float(np.sum(W * (A * np.log(p0) + B * np.log1p(-p0))))
    lrt = max(0.0, 2.0 * (-float(best.fun) - ll_bin))
    return dict(mu=mu, s=s, rho=1.0 / (1.0 + s), alpha=mu * s, beta=(1 - mu) * s, mu_pooled=float(p0),
                p_lrt=0.5 * stats.chi2.sf(lrt, 1) if lrt > 0 else 1.0, converged=bool(best.success))


def beta_tails(alpha, beta):
    """Fractions of cells beyond 2:1 for pi ~ Beta(alpha, beta): centered on the Beta median (F_c, the snapshot
    estimate) and uncentered around 1:1 (F_unc, used for imprinted controls); variance of logit(pi)."""
    m = min(max(stats.beta.ppf(0.5, alpha, beta), 1e-12), 1 - 1e-12)
    c = special.logit(m)
    f_c = stats.beta.cdf(special.expit(c - LN2), alpha, beta) + stats.beta.sf(special.expit(c + LN2), alpha, beta)
    f_unc = stats.beta.cdf(1 / 3, alpha, beta) + stats.beta.sf(2 / 3, alpha, beta)
    var_logit = special.polygamma(1, alpha) + special.polygamma(1, beta)
    return dict(F_c=float(f_c), F_unc=float(f_unc), var_logit=float(var_logit), sd_logit=float(np.sqrt(var_logit)),
                centre_frac=float(m))


def normal_tail(var):
    """Two-sided fraction beyond 2:1 for a centered normal log ratio with variance var."""
    return 2.0 * stats.norm.sf(LN2 / np.sqrt(np.asarray(var, float)))


def r_filter(kappa, g):
    """Variance kept when a telegraph-model rate process passes a first-order filter. kappa = k_on + k_off in units
    of the mRNA decay rate, g = mRNA lifetime / filter time. Tends to g/(1+g) for fast switching."""
    kappa = np.asarray(kappa, float)
    g = np.asarray(g, float)
    return g * (kappa + 1.0 + g) / ((1.0 + g) * (kappa + g))


def raw_tail_check(a, b, fit, nmin=20):
    """Observed, beta-binomial-expected and binomial-expected numbers of cells (n >= nmin) beyond 2:1 around the
    fitted median, using continuity-corrected log2 ratios."""
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    n = a + b
    keep = n >= nmin
    if keep.sum() == 0:
        return dict(n_cells_hi=0, obs=np.nan, exp_bb=np.nan, exp_bin=np.nan)
    a, b, n = a[keep], b[keep], n[keep]
    m = min(max(stats.beta.ppf(0.5, fit["alpha"], fit["beta"]), 1e-12), 1 - 1e-12)
    lo2 = np.log2(m / (1 - m)) - 1.0
    hi2 = np.log2(m / (1 - m)) + 1.0
    r = np.log2((a + 0.5) / (b + 0.5))
    obs = int(np.sum((r < lo2) | (r > hi2)))
    a_lo = np.ceil((2 ** lo2 * (n + 0.5) - 0.5) / (1 + 2 ** lo2)) - 1
    a_hi = np.floor((2 ** hi2 * (n + 0.5) - 0.5) / (1 + 2 ** hi2)) + 1
    bb = stats.betabinom
    p_bb = np.where(a_lo >= 0, bb.cdf(a_lo, n, fit["alpha"], fit["beta"]), 0.0) + \
        np.where(a_hi <= n, bb.sf(a_hi - 1, n, fit["alpha"], fit["beta"]), 0.0)
    mu0 = fit["mu_pooled"]
    p_bin = np.where(a_lo >= 0, stats.binom.cdf(a_lo, n, mu0), 0.0) + \
        np.where(a_hi <= n, stats.binom.sf(a_hi - 1, n, mu0), 0.0)
    return dict(n_cells_hi=int(keep.sum()), obs=obs, exp_bb=float(p_bb.sum()), exp_bin=float(p_bin.sum()))


_GH_X, _GH_W = np.polynomial.hermite.hermgauss(80)


def _ln_negll(theta, a, b, w):
    m, logs = theta
    z = m + np.sqrt(2.0) * np.exp(logs) * _GH_X
    lp = -np.logaddexp(0, -z)
    lq = -np.logaddexp(0, z)
    L = a[:, None] * lp[None, :] + b[:, None] * lq[None, :] + np.log(_GH_W / np.sqrt(np.pi))[None, :]
    return -np.sum(w * special.logsumexp(L, axis=1))


def fit_ln(a, b):
    """Sensitivity model: logit-normal mixing distribution instead of Beta. Returns the fraction beyond 2:1."""
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    A, B, W = _collapse(a, b)
    mu0 = (a.sum() + 0.5) / (a.sum() + b.sum() + 1.0)
    best = None
    for s0 in (0.05, 0.2, 0.6, 1.5):
        r = optimize.minimize(_ln_negll, x0=[special.logit(mu0), np.log(s0)], args=(A, B, W), method="L-BFGS-B",
                              bounds=[(-12, 12), (np.log(1e-3), np.log(20.0))])
        if best is None or r.fun < best.fun:
            best = r
    s = float(np.exp(best.x[1]))
    return dict(ln_s=s, F_ln=float(2 * stats.norm.sf(LN2 / s)))
