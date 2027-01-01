"""Numbers for all conditions together (cancer frame plus other conditions), called by 11_numbers.py.

Reads only results/adjudication_summary.json (written by 08_adjudication.py).

Rates. Held-out screenable records with a confirmed figure impossible as printed (a), or impossible or inconsistent
(a or b), over all held-out screenable records of both frames, with Wilson 95% intervals, the method used for each
frame. Step 8 writes the same rates under "both"; this step recomputes them from the per-frame counts and stops if
they differ.

Miss-adjusted total. In frame f, n_f of the pool_f unflagged screenable held-out records were read in full and k_f
held a confirmed figure, so pool_f * k_f / n_f unflagged records are estimated to hold one. The pooled total is the
sum over frames of the flagged and confirmed records, the records flagged only by a third-tier rule and confirmed,
and these estimates (a stratified estimate, each frame weighted by its unflagged pool), over all held-out screenable
records. Only the estimate for unflagged records is uncertain; flagged records were all adjudicated.

Interval. The 95% interval for the missed records M = pool_1 p_1 + pool_2 p_2 is the exact interval obtained by
inverting the two tails of the distribution of the stratified estimate T = pool_1 X_1 / n_1 + pool_2 X_2 / n_2
(X_f binomial with n_f trials and probability p_f), each at 2.5%, taking for each M the largest tail probability over
every split of M between the frames. Its coverage is at least 95% whatever the split, and for a single frame it is
the Clopper-Pearson interval used for each frame in step 8; the step checks that it reproduces those intervals for
both frames before pooling. Like the per-frame intervals, it treats the reading as sampling with replacement.
"""
import importlib

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import binom

adj08 = importlib.import_module("08_adjudication")   # the Wilson and Clopper-Pearson functions of step 8

ALPHA = 0.05
FRAMES = ("primary", "secondary")
GRID = 401          # points on each line pool_1 p_1 + pool_2 p_2 = M before refining the largest tail probability


def _close(x, y, rel=1e-9):
    return abs(x - y) <= rel * max(abs(x), abs(y), 1e-300)


class Stratified:
    """Exact tail-inversion interval for sum_f pool_f p_f from x_f of n_f sampled records in each stratum."""

    def __init__(self, strata):
        # strata: list of (k, n, pool) with integer k, n, pool; one or two strata
        if not 1 <= len(strata) <= 2:
            raise ValueError("one or two strata")
        self.k = [s[0] for s in strata]
        self.n = [s[1] for s in strata]
        self.pool = [s[2] for s in strata]
        # integer score proportional to T: x_1 pool_1 n_2 + x_2 pool_2 n_1 (exact comparisons, no rounding)
        if len(strata) == 1:
            self.coef = [1]
        else:
            self.coef = [self.pool[0] * self.n[1], self.pool[1] * self.n[0]]
        grids = np.meshgrid(*[np.arange(n + 1) for n in self.n], indexing="ij")
        score = sum(c * g for c, g in zip(self.coef, grids))
        s_obs = sum(c * k for c, k in zip(self.coef, self.k))
        self.le = (score <= s_obs).astype(float)      # outcomes with T at most the observed value
        self.ge = (score >= s_obs).astype(float)      # outcomes with T at least the observed value
        self.est = sum(pl * k / n for pl, k, n in zip(self.pool, self.k, self.n))
        self.top = float(sum(self.pool))

    def _tail(self, mask, ps):
        """Tail probability for rows of probabilities ps (shape G x strata)."""
        pm = [binom.pmf(np.arange(n + 1)[None, :], n, ps[:, [f]]) for f, n in enumerate(self.n)]
        if len(self.n) == 1:
            return pm[0] @ mask
        return np.einsum("gi,ij,gj->g", pm[0], mask, pm[1])

    def _ps(self, m, t):
        """Probabilities on the line pool_1 p_1 + pool_2 p_2 = m, with t = pool_1 p_1."""
        t = np.atleast_1d(np.asarray(t, dtype=float))
        if len(self.n) == 1:
            return np.clip(t / self.pool[0], 0, 1)[:, None]
        return np.column_stack([np.clip(t / self.pool[0], 0, 1), np.clip((m - t) / self.pool[1], 0, 1)])

    def _best(self, mask, m):
        """Largest tail probability over every split of m between the strata."""
        if len(self.n) == 1:
            return float(self._tail(mask, self._ps(m, m))[0])
        lo, hi = max(0.0, m - self.pool[1]), min(float(self.pool[0]), m)
        ts = np.linspace(lo, hi, GRID)
        vals = self._tail(mask, self._ps(m, ts))
        i = int(np.argmax(vals))
        a, b = ts[max(i - 1, 0)], ts[min(i + 1, GRID - 1)]
        best = float(vals[i])
        if b > a:
            r = minimize_scalar(lambda t: -float(self._tail(mask, self._ps(m, t))[0]), bounds=(a, b),
                                method="bounded", options=dict(xatol=1e-10 * max(1.0, self.top)))
            best = max(best, -float(r.fun))
        return best

    def _bisect(self, f, lo, hi, increasing):
        """Boundary of {m: f(m) >= ALPHA / 2} between lo and hi, for f increasing or decreasing in m."""
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            ok = f(mid) >= ALPHA / 2
            if increasing:
                hi, lo = (mid, lo) if ok else (hi, mid)
            else:
                lo, hi = (mid, hi) if ok else (lo, mid)
            if hi - lo <= 1e-12 * self.top:
                break
        return hi if increasing else lo

    def interval(self):
        if sum(self.k) == 0:
            lower = 0.0
        else:
            lower = self._bisect(lambda m: self._best(self.ge, m), 0.0, self.est, increasing=True)
        if all(k == n for k, n in zip(self.k, self.n)):
            upper = self.top
        else:
            upper = self._bisect(lambda m: self._best(self.le, m), self.est, self.top, increasing=False)
        return [lower, upper]


def pooled(adj):
    """Pooled rates, counts, and the stratified miss-adjusted total for numbers.json."""
    rates, ppv, o = adj["rates"], adj["ppv"], adj["open_reading"]
    n_scr = sum(rates[f]["screenable"] for f in FRAMES)
    out = dict(screenable=n_scr)
    for key in ("a", "ab"):
        k = sum(ppv[f][key]["k"] for f in FRAMES)
        p, ci = k / n_scr, adj08.wilson(k, n_scr)
        both = rates["both"][key]
        if both["k"] != k or both["n"] != n_scr or not _close(both["p"], p) or \
                not all(_close(x, y) for x, y in zip(both["ci"], ci)):
            raise SystemExit(f"pooled rate ({key}) differs from step 8's 'both' rate")
        out[key] = k
        out[f"rate_{key}"] = p
        out[f"rate_{key}_ci"] = ci
        out[f"rate_{key}_per_1000"] = round(1000 * p, 4)
        out[f"rate_{key}_per_1000_ci"] = [round(1000 * x, 4) for x in ci]

    # check that the stratified interval reduces to step 8's Clopper-Pearson interval for each frame
    for f in FRAMES:
        x = o[f]
        for key in ("a", "ab"):
            m = x[f"miss_{key}"]
            one = Stratified([(m["k"], m["n"], x["pool"])]).interval()
            cp = [x["pool"] * c for c in adj08.clopper(m["k"], m["n"])]
            ref = x["estimate"][key]["missed_records"][1:]
            if not all(abs(u - v) <= 1e-6 * max(1.0, v) for u, v in zip(one, cp)) or \
                    not all(_close(u, v) for u, v in zip(cp, ref)):
                raise SystemExit(f"single-frame interval ({f}, {key}) {one} differs from Clopper-Pearson {cp}")

    op = dict(read=sum(o[f]["read"] for f in FRAMES), pool=sum(o[f]["pool"] for f in FRAMES),
              confirmed_figures=sum(o[f]["confirmed_figures"] for f in FRAMES),
              confirmed_figures_a=sum(o[f]["confirmed_figures_a"] for f in FRAMES),
              records_with_rule_target=sum(o[f]["records_with_rule_target"] for f in FRAMES))
    est = {}
    for key in ("a", "ab"):
        strata = [(o[f][f"miss_{key}"]["k"], o[f][f"miss_{key}"]["n"], o[f]["pool"]) for f in FRAMES]
        s = Stratified(strata)
        missed = [s.est] + s.interval()
        caught = sum(ppv[f][key]["k"] for f in FRAMES)
        sec_only = sum(o[f]["estimate"][key]["secondary_only_confirmed"] for f in FRAMES)
        for f in FRAMES:      # the per-frame totals of step 8 are made of the same parts
            e = o[f]["estimate"][key]
            if not _close(e["total_records"][0], ppv[f][key]["k"] + e["secondary_only_confirmed"] +
                          e["missed_records"][0]):
                raise SystemExit(f"per-frame total ({f}, {key}) is not made of the expected parts")
        tot = [caught + sec_only + x for x in missed]
        op[f"miss_{key}"] = sum(k for k, _, _ in strata)
        est[key] = dict(missed_records=missed, missed_rate=[x / n_scr for x in missed],
                        secondary_only_confirmed=sec_only, total_records=tot,
                        total_rate=[t / n_scr for t in tot],
                        total_per_1000=[round(1000 * t / n_scr, 4) for t in tot],
                        share_caught=[caught / t for t in tot],
                        share_flagged_any=[(caught + sec_only) / t for t in tot])
    op["estimate"] = est
    out["open"] = op
    return out
