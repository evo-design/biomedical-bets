"""How many adenomas a study would need to detect the treatment-by-marker interaction seen in the digitized data.

Simulated studies resample the digitized adenomas (NNMT and DNMT1 kept together) within each arm x outcome cell,
with equal numbers of recurrent and non-recurrent adenomas in each arm. Each study is analyzed with
  (a) the DNMT1 case-control logistic model, recurrence ~ arm + DNMT1 + arm x DNMT1 (Wald test of the interaction), and
  (b) the joint model with NNMT and DNMT1 and both interactions (2-df likelihood-ratio test).
1,000 studies per size, two-sided alpha 0.05. Fits that do not converge (complete separation, only in small studies)
are counted as non-rejections and reported. The difference-in-means scale is computed analytically from the
digitized cell variances.

Writes results/power.tsv and results/power.json.
"""
import numpy as np
import pandas as pd
from scipy import stats

from common import RES, write_json

NSIM = 1000
SIZES = list(range(20, 201, 20))          # adenomas per arm (half recurrent)
rng = np.random.default_rng(2026122402)
ad = pd.read_csv(RES / "digitized_adenomas.tsv", sep="\t")
cells = {(a, r): ad[(ad.arm == a) & (ad.rec == r)][["NNMT", "DNMT1"]].values
         for a in ("berberine", "placebo") for r in (1, 0)}


def logit_fit(X, y, maxit=60):
    beta = np.zeros(X.shape[1])
    for _ in range(maxit):
        p = 1 / (1 + np.exp(-(X @ beta)))
        H = X.T @ (X * (p * (1 - p))[:, None])
        try:
            step = np.linalg.solve(H, X.T @ (y - p))
        except np.linalg.LinAlgError:
            return None
        beta = beta + step
        if not np.all(np.isfinite(beta)) or np.max(np.abs(beta)) > 50:
            return None                       # diverging: separation
        if np.max(np.abs(step)) < 1e-8:
            p = 1 / (1 + np.exp(-(X @ beta)))
            if np.any(p <= 1e-12) or np.any(p >= 1 - 1e-12):
                return None                   # fitted probabilities of 0 or 1: separation
            ll = float(np.sum(y * np.log(p) + (1 - y) * np.log(1 - p)))
            cov = np.linalg.inv(X.T @ (X * (p * (1 - p))[:, None]))
            return beta, cov, ll
    return None


rows = []
for n in SIZES:
    h = n // 2
    rej_d, rej_j, fail_d, fail_j = 0, 0, 0, 0
    for _ in range(NSIM):
        parts, arm, rec = [], [], []
        for (a, r), v in cells.items():
            parts.append(v[rng.integers(0, len(v), h)])
            arm += [a == "berberine"] * h
            rec += [r] * h
        V = np.vstack(parts) / 0.5
        ber, y = np.array(arm, float), np.array(rec, float)
        one = np.ones(len(y))
        fd = logit_fit(np.column_stack([one, ber, V[:, 1], ber * V[:, 1]]), y)
        if fd is None:
            fail_d += 1
        else:
            b, cov, _ = fd
            rej_d += abs(b[3] / np.sqrt(cov[3, 3])) > 1.959964
        ff = logit_fit(np.column_stack([one, ber, V[:, 0], V[:, 1], ber * V[:, 0], ber * V[:, 1]]), y)
        fr = logit_fit(np.column_stack([one, ber, V[:, 0], V[:, 1]]), y)
        if ff is None or fr is None:
            fail_j += 1
        else:
            rej_j += stats.chi2.sf(2 * (ff[2] - fr[2]), 2) < 0.05
    rows.append(dict(per_arm=n, recurrent_per_arm=h, power_dnmt1_logistic=rej_d / NSIM, power_joint=rej_j / NSIM,
                     nonconverged_dnmt1=fail_d, nonconverged_joint=fail_j))
    print(rows[-1], flush=True)
P = pd.DataFrame(rows)
P.to_csv(RES / "power.tsv", sep="\t", index=False)

# analytic: difference of (recurrent - non-recurrent) means between arms, equal cells of h = n/2 per arm x outcome
za, zb = stats.norm.ppf(0.975), stats.norm.ppf(0.80)
an = {}
for j, mk in enumerate(("NNMT", "DNMT1")):
    d = (cells[("berberine", 1)][:, j].mean() - cells[("berberine", 0)][:, j].mean()) - \
        (cells[("placebo", 1)][:, j].mean() - cells[("placebo", 0)][:, j].mean())
    s2 = sum(v[:, j].var(ddof=1) for v in cells.values())
    h = (za + zb) ** 2 * s2 / d ** 2              # adenomas per cell
    an[mk] = dict(did=d, per_arm=int(2 * np.ceil(h)), recurrent_per_arm=int(np.ceil(h)))


def first_reaching(col):
    hit = P[P[col] >= 0.80]
    return int(hit.per_arm.iloc[0]) if len(hit) else None


# grid size nearest above the published study: the smallest simulated size at least as large as the larger arm
cnt = pd.read_csv(RES / "counts.tsv", sep="\t").set_index(["panel", "group"])
largest_arm = max(int(cnt.loc[(p, "Rec"), "final_count"] + cnt.loc[(p, "Non-rec"), "final_count"]) for p in ("6A", "S6M"))
size_near_published = min(s for s in SIZES if s >= largest_arm)
power_at_published = {}
for col in ("power_dnmt1_logistic", "power_joint"):
    power_at_published[col] = float(P.loc[P.per_arm == size_near_published, col].iloc[0])
write_json(RES / "power.json", dict(nsim=NSIM, sizes=SIZES,
                                     n80_dnmt1_logistic=first_reaching("power_dnmt1_logistic"),
                                     n80_joint=first_reaching("power_joint"), analytic_difference=an,
                                     size_near_published=size_near_published,
                                     power_near_published=power_at_published,
                                     power_at_n80_dnmt1=float(P.loc[P.per_arm == first_reaching("power_dnmt1_logistic"), "power_dnmt1_logistic"].iloc[0]),
                                     power_at_n80_joint=float(P.loc[P.per_arm == first_reaching("power_joint"), "power_joint"].iloc[0]),
                                     nonconverged_total=int(P.nonconverged_dnmt1.sum() + P.nonconverged_joint.sum())))
print(an)
