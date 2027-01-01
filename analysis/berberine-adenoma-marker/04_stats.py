"""Statistics on the printed values and on the digitized adenomas.

1. Implied sample size: which n reproduce a printed Pearson r and two-sided P (half a unit of rounding on both).
2. Digitized scatter panels: Pearson r and P; P after leaving out any one point.
3. Cross-panel check: sorted scatter values against sorted violin values in each arm x outcome x marker group.
4. Test audit: for each violin panel, Student, Welch and exact Mann-Whitney P (two- and one-sided) from two
   digitizations (violin marks; scatter values), with a 95% band from jittering every value by N(0, sigma).
   Paired t tests: share of random pairings whose P lies within 5% of the printed value.
5. Placebo drop-one: Student P for NNMT and DNMT1 after leaving out each recurrent adenoma (the 16 + 16 of the text).
6. Interaction (paired values from the scatter panels): between-arm difference of recurrent-minus-non-recurrent means
   (Welch standard errors, Satterthwaite df), case-control logistic models with arm-specific intercepts (ratio of
   recurrence odds ratios per 0.5 units), a joint 2-df likelihood-ratio test, the combined score DNMT1 - NNMT, and
   the low-NNMT/high-DNMT1 quadrant at pooled medians; exploratory reweighting to the trial's recurrence counts.
7. Integer checks.

Writes results/stats.json, results/test_audit.tsv, results/interaction.tsv, results/implied_n.tsv,
results/digitized_adenomas.tsv (one row per adenoma in the scatter panels).
"""
import numpy as np
import pandas as pd
from scipy import stats

from common import PRINTED, RES, TRIAL, VIOLIN_OF, SCATTER_OF, write_json

rng = np.random.default_rng(20261224)
marks = pd.read_csv(RES / "marks.tsv", sep="\t")
out = {}


# ---------------------------------------------------------------- 1. implied n
def pearson_p(r, n):
    t = abs(r) * np.sqrt((n - 2) / (1 - r * r))
    return 2 * stats.t.sf(t, n - 2)


rows = []
for key in ("S6M", "6A"):
    r, p = PRINTED[f"{key}_r"], PRINTED[f"{key}_p"]
    comp = []
    for n in range(3, 1001):
        lo, hi = pearson_p(abs(r) + 5e-5, n), pearson_p(abs(r) - 5e-5, n)
        ok = lo <= p + 5e-5 and hi >= p - 5e-5
        if ok:
            comp.append(n)
        if 25 <= n <= 40 or ok:
            rows.append(dict(panel=key, n=n, p_two_sided=round(pearson_p(r, n), 7), p_min=round(lo, 7),
                             p_max=round(hi, 7), compatible=ok))
    out[f"implied_n_{key}"] = comp
    for n in (30, 32, 33):
        out[f"pearson_p_{key}_n{n}"] = pearson_p(r, n)
    out[f"pearson_p_one_sided_{key}_n30_34"] = [pearson_p(r, n) / 2 for n in range(30, 35)]
pd.DataFrame(rows).to_csv(RES / "implied_n.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- 2. digitized scatter
ad = []
for arm, panel in SCATTER_OF.items():
    s = marks[marks.panel == panel]
    for _, m in s.iterrows():
        ad.append(dict(arm=arm, rec=int(m.group == "Rec"), NNMT=m.x_value, DNMT1=m.y_value, panel=panel,
                       x_px=m.x_px, y_px=m.y_px))
ad = pd.DataFrame(ad).sort_values(["arm", "rec", "NNMT", "DNMT1"]).reset_index(drop=True)
ad.to_csv(RES / "digitized_adenomas.tsv", sep="\t", index=False, float_format="%.5f")
for arm, panel in SCATTER_OF.items():
    s = ad[ad.arm == arm]
    r, p = stats.pearsonr(s.NNMT, s.DNMT1)
    out[f"scatter_{panel}"] = dict(n=len(s), n_rec=int(s.rec.sum()), n_non=int((1 - s.rec).sum()), r=r, p=p)
    drops = [stats.pearsonr(np.delete(s.NNMT.values, i), np.delete(s.DNMT1.values, i)) for i in range(len(s))]
    out[f"scatter_{panel}"]["dropone_p_min"] = min(d[1] for d in drops)
    out[f"scatter_{panel}"]["dropone_p_max"] = max(d[1] for d in drops)
    out[f"scatter_{panel}"]["dropone_r_min"] = min(d[0] for d in drops)
    out[f"scatter_{panel}"]["dropone_r_max"] = max(d[0] for d in drops)

# ---------------------------------------------------------------- 3. cross-panel agreement
diffs, cross = [], {}
for (arm, mk), vp in VIOLIN_OF.items():
    for rec, g in ((1, "Rec"), (0, "Non-rec")):
        a = np.sort(ad[(ad.arm == arm) & (ad.rec == rec)][mk].values)
        b = np.sort(marks[(marks.panel == vp) & (marks.group == g)].y_value.values)
        if len(a) != len(b):
            raise SystemExit(f"{arm} {mk} {g}: scatter {len(a)} vs violin {len(b)} values")
        diffs.extend(a - b)
        cross[f"{vp}_{g}"] = float(np.mean(np.abs(a - b)))
out["cross_panel_mad"] = cross
out["cross_panel_mad_max"] = max(cross.values())
out["cross_panel_mad_min"] = min(cross.values())
# digitization noise of one value: SD of matched differences / sqrt(2), floored at 0.005 units
SIG = max(0.005, float(np.std(diffs, ddof=1) / np.sqrt(2)))
out["jitter_sigma"] = SIG
out["jitter_sigma_raw"] = float(np.std(diffs, ddof=1) / np.sqrt(2))


# ---------------------------------------------------------------- 4. test audit
def mwu_null(n1, n2):
    """Exact null distribution of the Mann-Whitney U statistic (no ties): counts for U = 0..n1*n2."""
    f = np.zeros((n1 + 1, n2 + 1, n1 * n2 + 1))
    f[0, :, 0] = 1
    f[:, 0, 0] = 1
    for i in range(1, n1 + 1):
        for j in range(1, n2 + 1):
            f[i, j, j:] += f[i - 1, j, : n1 * n2 + 1 - j]   # largest value from sample 1 beats all j of sample 2
            f[i, j, :] += f[i, j - 1, :]
    c = f[n1, n2]
    return c / c.sum()


def ttests(rec, non):
    """Vectorized Student and Welch t tests: rec (k x n1), non (k x n2); two-sided P."""
    n1, n2 = rec.shape[1], non.shape[1]
    m1, m2 = rec.mean(1), non.mean(1)
    v1, v2 = rec.var(1, ddof=1), non.var(1, ddof=1)
    sp = ((n1 - 1) * v1 + (n2 - 1) * v2) / (n1 + n2 - 2)
    ts = (m1 - m2) / np.sqrt(sp * (1 / n1 + 1 / n2))
    ps = 2 * stats.t.sf(np.abs(ts), n1 + n2 - 2)
    se2 = v1 / n1 + v2 / n2
    tw = (m1 - m2) / np.sqrt(se2)
    dfw = se2 ** 2 / ((v1 / n1) ** 2 / (n1 - 1) + (v2 / n2) ** 2 / (n2 - 1))
    pw = 2 * stats.t.sf(np.abs(tw), dfw)
    return ps, pw


def tests(rec, non, null):
    """P values (two-sided, and one-sided in the direction observed) for the unpaired tests; rec, non are k x n."""
    ps, pw = ttests(rec, non)
    U = (rec[:, :, None] > non[:, None, :]).sum((1, 2))
    cdf = np.cumsum(null)
    lower = cdf[U]                        # P(U' <= U)
    upper = 1 - np.concatenate([[0], cdf])[U]   # P(U' >= U)
    m2s = np.minimum(1, 2 * np.minimum(lower, upper))
    m1s = np.minimum(lower, upper)
    return dict(student_2s=ps, student_1s=ps / 2, welch_2s=pw, welch_1s=pw / 2, mwu_2s=m2s, mwu_1s=m1s)


def digitizations(arm, mk):
    vp = VIOLIN_OF[(arm, mk)]
    v = marks[marks.panel == vp]
    s = ad[ad.arm == arm]
    return {"violin": (v[v.group == "Rec"].y_value.values, v[v.group == "Non-rec"].y_value.values),
            "scatter": (s[s.rec == 1][mk].values, s[s.rec == 0][mk].values)}


NJ = 2000
audit = []
for (arm, mk), vp in sorted(VIOLIN_OF.items(), key=lambda x: x[1]):
    printed = PRINTED[f"{vp}_p"]
    for dn, (rec, non) in digitizations(arm, mk).items():
        null = mwu_null(len(rec), len(non))
        point = {k: float(v[0]) for k, v in tests(rec[None], non[None], null).items()}
        # check the vectorized tests against scipy on the observed values
        ck = dict(student_2s=stats.ttest_ind(rec, non).pvalue, welch_2s=stats.ttest_ind(rec, non, equal_var=False).pvalue,
                  mwu_2s=stats.mannwhitneyu(rec, non, method="exact").pvalue)
        for k, v in ck.items():
            if abs(point[k] - v) > 1e-9:
                raise SystemExit(f"{vp} {dn} {k}: vectorized {point[k]} vs scipy {v}")
        jit = tests(rec[None] + rng.normal(0, SIG, (NJ, len(rec))), non[None] + rng.normal(0, SIG, (NJ, len(non))), null)
        for k in point:
            lo, hi = np.quantile(jit[k], [0.025, 0.975])
            audit.append(dict(panel=vp, arm=arm, marker=mk, digitization=dn, n_rec=len(rec), n_non=len(non), test=k,
                              p=point[k], band_lo=lo, band_hi=hi, printed=printed, ratio=point[k] / printed,
                              inside=bool(lo <= printed <= hi)))
A = pd.DataFrame(audit)
A.to_csv(RES / "test_audit.tsv", sep="\t", index=False, float_format="%.6g")
verdict = {}
for (vp, test), g in A.groupby(["panel", "test"]):
    verdict[f"{vp}_{test}"] = "match" if g.inside.all() else ("excluded" if not g.inside.any() else "ambiguous")
out["test_verdict"] = verdict
out["test_p"] = {f"{r.panel}_{r.test}_{r.digitization}": r.p for r in A.itertuples()}
out["test_band"] = {f"{r.panel}_{r.test}_{r.digitization}": [r.band_lo, r.band_hi] for r in A.itertuples()}


def paired_p(x, y):
    """Vectorized two-sided paired t test over rows of x and y (k x n)."""
    d = x - y
    n = d.shape[1]
    t = d.mean(1) / (d.std(1, ddof=1) / np.sqrt(n))
    return 2 * stats.t.sf(np.abs(t), n - 1)


# paired t tests over random pairings (violin marks; one recurrent mark dropped at random when 17 vs 16)
NPAIR = 20000
paired = {}
for (arm, mk), vp in sorted(VIOLIN_OF.items(), key=lambda x: x[1]):
    rec, non = digitizations(arm, mk)["violin"]
    printed = PRINTED[f"{vp}_p"]
    k = min(len(rec), len(non))
    R_ = np.array([rng.permutation(rec)[:k] for _ in range(NPAIR)])
    N_ = np.array([rng.permutation(non)[:k] for _ in range(NPAIR)])
    ps = paired_p(R_, N_)
    paired[vp] = dict(share_within_5pct=float(np.mean(np.abs(ps - printed) <= 0.05 * printed)),
                      p_min=float(ps.min()), p_max=float(ps.max()), n_pairs=k)
# both berberine panels under one shared pairing of rows (paired NNMT and DNMT1 from the scatter values)
b = ad[ad.arm == "berberine"]
br, bn = b[b.rec == 1][["NNMT", "DNMT1"]].values, b[b.rec == 0][["NNMT", "DNMT1"]].values
pi = np.array([rng.permutation(len(br)) for _ in range(NPAIR)])
pj = np.array([rng.permutation(len(bn)) for _ in range(NPAIR)])
p1 = paired_p(br[pi, 0], bn[pj, 0])
p2 = paired_p(br[pi, 1], bn[pj, 1])
both = int(np.sum((np.abs(p1 - PRINTED["6B_p"]) <= 0.05 * PRINTED["6B_p"]) &
                  (np.abs(p2 - PRINTED["6C_p"]) <= 0.05 * PRINTED["6C_p"])))
paired["6B_and_6C_shared"] = dict(share_within_5pct=both / NPAIR, n_pairings=NPAIR, hits=both)
out["paired"] = paired

# ---------------------------------------------------------------- 5. placebo drop-one (paired scatter values)
pl = ad[ad.arm == "placebo"]
pr, pn = pl[pl.rec == 1], pl[pl.rec == 0]
NJD = 2000
drop = []
for i in range(len(pr)):
    keep = pr.drop(pr.index[i])
    row = {}
    for mk, key in (("NNMT", "6E"), ("DNMT1", "6F")):
        r_, n_ = keep[mk].values, pn[mk].values
        p0 = stats.ttest_ind(r_, n_).pvalue
        j, _ = ttests(r_[None] + rng.normal(0, SIG, (NJD, len(r_))), n_[None] + rng.normal(0, SIG, (NJD, len(n_))))
        lo, hi = np.quantile(j, [0.025, 0.975])
        row[f"p{key.lower()}"] = p0
        row[f"ok{key.lower()}"] = bool(lo <= PRINTED[f"{key}_p"] <= hi)
    drop.append(row)
D = pd.DataFrame(drop)
full_e = stats.ttest_ind(pr.NNMT, pn.NNMT).pvalue
full_f = stats.ttest_ind(pr.DNMT1, pn.DNMT1).pvalue
out["placebo_dropone"] = dict(n=len(D), both_reproduce=int((D.ok6e & D.ok6f).sum()), nnmt_reproduce=int(D.ok6e.sum()),
                              dnmt1_reproduce=int(D.ok6f.sum()), p6e_min=D.p6e.min(), p6e_max=D.p6e.max(),
                              p6f_min=D.p6f.min(), p6f_max=D.p6f.max(), full_p6e=full_e, full_p6f=full_f)
D.to_csv(RES / "placebo_dropone.tsv", sep="\t", index=False, float_format="%.6g")


# ---------------------------------------------------------------- 6. interaction
def logit_fit(X, y, maxit=100):
    """Logistic regression by Newton-Raphson; returns (beta, cov, loglik, converged)."""
    beta = np.zeros(X.shape[1])
    for _ in range(maxit):
        eta = X @ beta
        p = 1 / (1 + np.exp(-eta))
        W = p * (1 - p)
        H = X.T @ (X * W[:, None])
        step = np.linalg.solve(H, X.T @ (y - p))
        beta = beta + step
        if np.max(np.abs(step)) < 1e-10:
            break
    else:
        return beta, None, None, False
    p = 1 / (1 + np.exp(-(X @ beta)))
    ll = float(np.sum(y * np.log(p) + (1 - y) * np.log(1 - p)))
    cov = np.linalg.inv(X.T @ (X * (p * (1 - p))[:, None]))
    return beta, cov, ll, True


def did(x, arm, rec):
    """Berberine minus placebo difference of (recurrent - non-recurrent) means, Welch SE, Satterthwaite df."""
    parts, est = [], {}
    for a in ("berberine", "placebo"):
        r_, n_ = x[(arm == a) & (rec == 1)], x[(arm == a) & (rec == 0)]
        est[a] = r_.mean() - n_.mean()
        est[a + "_welch_p"] = stats.ttest_ind(r_, n_, equal_var=False).pvalue
        parts += [(r_.var(ddof=1) / len(r_), len(r_) - 1), (n_.var(ddof=1) / len(n_), len(n_) - 1)]
    d = est["berberine"] - est["placebo"]
    se = np.sqrt(sum(v for v, _ in parts))
    df = sum(v for v, _ in parts) ** 2 / sum(v * v / k for v, k in parts)
    tc = stats.t.ppf(0.975, df)
    return dict(diff_berberine=est["berberine"], diff_placebo=est["placebo"],
                welch_p_berberine=est["berberine_welch_p"], welch_p_placebo=est["placebo_welch_p"],
                did=d, lo=d - tc * se, hi=d + tc * se, p=2 * stats.t.sf(abs(d / se), df), df=df)


arm, rec = ad.arm.values, ad.rec.values.astype(float)
ber = (arm == "berberine").astype(float)
inter = {}
ad["score"] = ad.DNMT1 - ad.NNMT
for mk in ("NNMT", "DNMT1", "score"):
    x = ad[mk].values
    res = did(x, arm, rec)
    X = np.column_stack([np.ones(len(x)), ber, x / 0.5, ber * x / 0.5])
    beta, cov, ll, conv = logit_fit(X, rec)
    if not conv:
        raise SystemExit(f"{mk}: logistic fit did not converge")
    b_, se_ = beta[3], np.sqrt(cov[3, 3])
    # 1-df likelihood-ratio test of the interaction, beside the Wald P
    _, _, ll0, conv0 = logit_fit(X[:, :3], rec)
    if not conv0:
        raise SystemExit(f"{mk}: reduced logistic fit did not converge")
    res.update(ror=np.exp(b_), ror_lo=np.exp(b_ - 1.96 * se_), ror_hi=np.exp(b_ + 1.96 * se_),
               ror_p=2 * stats.norm.sf(abs(b_ / se_)), ror_lrt=2 * (ll - ll0), ror_lrt_p=stats.chi2.sf(2 * (ll - ll0), 1),
               or_placebo=np.exp(beta[2]), or_berberine=np.exp(beta[2] + b_))
    inter[mk] = res
# joint 2-df likelihood-ratio test
n_, d_ = ad.NNMT.values / 0.5, ad.DNMT1.values / 0.5
Xf = np.column_stack([np.ones(len(ad)), ber, n_, d_, ber * n_, ber * d_])
Xr = Xf[:, :4]
_, _, llf, c1 = logit_fit(Xf, rec)
_, _, llr, c2 = logit_fit(Xr, rec)
if not (c1 and c2):
    raise SystemExit("joint model did not converge")
lr = 2 * (llf - llr)
inter["joint"] = dict(lr=lr, p=stats.chi2.sf(lr, 2))
# quadrant at pooled medians (Haldane 0.5 correction, Woolf interval)
mN, mD = ad.NNMT.median(), ad.DNMT1.median()
ad["quad"] = ((ad.NNMT < mN) & (ad.DNMT1 > mD)).astype(int)
tab, lor, var = {}, [], []
for a in ("berberine", "placebo"):
    s = ad[ad.arm == a]
    t = [int(((s.quad == 1) & (s.rec == 1)).sum()), int(((s.quad == 1) & (s.rec == 0)).sum()),
         int(((s.quad == 0) & (s.rec == 1)).sum()), int(((s.quad == 0) & (s.rec == 0)).sum())]
    tab[a] = t
    aa, bb, cc, dd = np.array(t) + 0.5
    lor.append(np.log(aa * dd / (bb * cc)))
    var.append(1 / aa + 1 / bb + 1 / cc + 1 / dd)
dl, sd = lor[0] - lor[1], np.sqrt(sum(var))
inter["quadrant"] = dict(median_nnmt=mN, median_dnmt1=mD, ror=np.exp(dl), ror_lo=np.exp(dl - 1.96 * sd),
                         ror_hi=np.exp(dl + 1.96 * sd), p=2 * stats.norm.sf(abs(dl / sd)),
                         berberine_in_rec_non_out_rec_non=tab["berberine"], placebo_in_rec_non_out_rec_non=tab["placebo"])
# exploratory: reweight sampled adenomas to the trial's recurrence counts (random sampling within arm x outcome assumed)
rw = {}
for a in ("berberine", "placebo"):
    s = ad[ad.arm == a]
    nrec_trial, n_trial = TRIAL[a]
    w_r = nrec_trial / (s.rec == 1).sum()
    w_n = (n_trial - nrec_trial) / (s.rec == 0).sum()
    for q in (1, 0):
        r1 = ((s.quad == q) & (s.rec == 1)).sum() * w_r
        r0 = ((s.quad == q) & (s.rec == 0)).sum() * w_n
        rw[f"{a}_{'in' if q else 'out'}"] = r1 / (r1 + r0)
inter["reweighted_risk"] = rw
# spread of DNMT1 by arm in recurrent adenomas
inter["sd"] = {f"{a}_{mk}_{'rec' if r else 'non'}": float(ad[(ad.arm == a) & (ad.rec == r)][mk].std(ddof=1))
               for a in ("berberine", "placebo") for mk in ("NNMT", "DNMT1") for r in (1, 0)}
inter["means"] = {f"{a}_{mk}_{'rec' if r else 'non'}": float(ad[(ad.arm == a) & (ad.rec == r)][mk].mean())
                  for a in ("berberine", "placebo") for mk in ("NNMT", "DNMT1") for r in (1, 0)}
out["interaction"] = inter
pd.DataFrame([dict(term=k, **{kk: vv for kk, vv in v.items() if not isinstance(vv, list)})
              for k, v in inter.items() if k in ("NNMT", "DNMT1", "score")]).to_csv(
    RES / "interaction.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- 7. integers
counts = pd.read_csv(RES / "counts.tsv", sep="\t").set_index(["panel", "group"])
out["integers"] = dict(stated_total=PRINTED["6A_n_stated"] + PRINTED["S6M_n_stated"],
                       plotted_total=int(sum(counts.loc[(p, g), "final_count"]
                                             for p in (SCATTER_OF["berberine"], SCATTER_OF["placebo"])
                                             for g in ("Rec", "Non-rec"))),
                       trial_berberine_pct=100 * TRIAL["berberine"][0] / TRIAL["berberine"][1],
                       trial_placebo_pct=100 * TRIAL["placebo"][0] / TRIAL["placebo"][1],
                       trial_n=TRIAL["berberine"][1] + TRIAL["placebo"][1])

out["jitter_draws"] = NJ
out["random_pairings"] = NPAIR
write_json(RES / "stats.json", out)
for k in ("implied_n_S6M", "implied_n_6A", "scatter_S6M", "scatter_6A", "cross_panel_mad_max", "jitter_sigma",
          "test_verdict", "paired", "placebo_dropone"):
    print(k, out[k])
for k, v in inter.items():
    print(k, {kk: (round(vv, 4) if isinstance(vv, float) else vv) for kk, vv in v.items()})
