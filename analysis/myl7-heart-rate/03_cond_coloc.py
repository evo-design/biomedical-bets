"""Is the G118S heart-rate signal separate from the GCK glucose signals next door?

Three tests on summary statistics within +/-500 kb of G118S, with UK Biobank LD (signed r) as the reference:
  1. Conditional analysis: for each glycaemic dataset, select up to 10 GCK-region signals by stepwise conditional
     selection on summary z (entry p < 5e-8; G118S not eligible; pairs with |r| > 0.95 not both entered), then compute
     G118S's glycaemic z conditional on them. The same signals are used to condition G118S's heart-rate z.
  2. Glucose mediation: if G118S lowered heart rate through glucose, each GCK glucose signal would move heart rate by
     R x its glucose effect, where R = beta_HR / beta_glucose at G118S in the same cohort (95% Fieller interval).
     Observed vs predicted, and the inverse-variance-weighted ratio over the signals, both as if independent and with
     LD among them modeled (generalized least squares).
  3. Colocalisation (Wakefield approximate Bayes factors, one causal variant per trait; prior SD 0.15 for SD-scaled
     traits, 0.15 x estimated trait SD for MAGIC; p1 = p2 = 1e-4, p12 = 5e-6 or 1e-5; windows +/-250 and +/-75 kb),
     on marginal glucose statistics and on glucose statistics conditional on the selected signals.
Writes results/conditional_glycaemic.tsv, gck_signals.tsv, hr_conditional.tsv, mediation.tsv, mediation_ivw.tsv,
coloc.tsv and ld_partners.tsv. Runs through SLURM after 02 (under a minute).
"""
import numpy as np
import pandas as pd
from scipy.stats import norm

from common import RES, WORK, G118S, HALF, LOADERS

R_all = np.load(WORK / "ukbld_pm600kb.npz")["R"].astype(np.float64)
panel = pd.read_csv(WORK / "ukbld_pm600kb_variants.tsv", sep="\t")
panel["idx"] = np.arange(len(panel))
P19 = G118S["pos19"]
GI = int(panel.index[(panel.position == P19) & (panel.allele2 == G118S["alt"])][0])
NAMES = ["mvp_hr", "ukb_pulse", "mvp_glu", "mvp_a1c", "ukb_glu", "ukb_a1c", "magic_fg", "magic_a1c"]
HR = ("mvp_hr", "ukb_pulse")
GLY = [n for n in NAMES if n not in HR]


def load(name):
    """Dataset matched to the LD panel (hg19 position for Pan-UKBB, rsid otherwise), signed to panel allele2."""
    df = LOADERS[name]()
    m = df.merge(panel, left_on="pos19", right_on="position") if "pos19" in df.columns else df.merge(panel, on="rsid")
    rows = []
    for r in m.itertuples():
        a1, a2 = str(r.allele1).upper(), str(r.allele2).upper()
        ref, alt = str(r.ref).upper(), str(r.alt).upper()
        if (ref, alt) == (a1, a2):
            s = 1
        elif (ref, alt) == (a2, a1):
            s = -1
        else:
            continue  # allele mismatch (multi-allelic sites, strand flips not attempted)
        rows.append((r.idx, s * r.beta, r.se, r.p, r.eaf if s == 1 else 1 - r.eaf, r.n))
    x = pd.DataFrame(rows, columns=["idx", "beta", "se", "p", "eaf2", "n"]).dropna(subset=["beta", "se"])
    x = x[x.se > 0].drop_duplicates("idx")
    pos = panel.loc[x.idx, "position"].values
    x = x[(pos >= P19 - HALF) & (pos <= P19 + HALF)]
    x["z"] = x.beta / x.se
    return x.set_index("idx").sort_index()


def cond_z(z, R, S, j, return_factor=False):
    """Joint z of variant j given the variants in S. With return_factor, also sqrt(1 - R_jS R_SS^-1 R_Sj), the factor
    by which the conditional standard error is smaller in inverse (conditional SE = marginal SE / factor)."""
    if not S:
        return (z[j], 1.0) if return_factor else z[j]
    RSS = R[np.ix_(S, S)] + 1e-4 * np.eye(len(S))
    RjS = R[j, S]
    w = np.linalg.solve(RSS, RjS)
    f = np.sqrt(max(1 - RjS @ w, 1e-6))
    return ((z[j] - w @ z[S]) / f, f) if return_factor else (z[j] - w @ z[S]) / f


def fieller(b_num, se_num, b_den, se_den, zc=1.959964):
    """95% Fieller interval for b_num / b_den, treating the two estimates as independent; NaN if unbounded."""
    a = b_den ** 2 - zc ** 2 * se_den ** 2
    b = -2 * b_num * b_den
    c = b_num ** 2 - zc ** 2 * se_num ** 2
    disc = b * b - 4 * a * c
    if a <= 0 or disc < 0:
        return np.nan, np.nan
    return tuple(sorted([(-b - np.sqrt(disc)) / (2 * a), (-b + np.sqrt(disc)) / (2 * a)]))


def stepwise(d, pthr=5e-8, maxk=10, exclude=(GI,)):
    idx = d.index.values
    z = d.z.values
    R = R_all[np.ix_(idx, idx)]
    S = []
    elig = np.array([v not in exclude for v in idx])
    for _ in range(maxk):
        cz = np.array([cond_z(z, R, S, j) if (elig[j] and j not in S) else 0.0 for j in range(len(idx))])
        if S:
            cz[np.abs(R[:, S]).max(axis=1) > 0.95] = 0.0
        j = int(np.argmax(np.abs(cz)))
        if 2 * norm.sf(abs(cz[j])) >= pthr:
            break
        S.append(j)
    return S, R, idx, z


def labf(beta, se, W):
    V = se ** 2
    r = W / (V + W)
    z = beta / se
    return 0.5 * np.log(1 - r) + 0.5 * r * z ** 2


def lse(a):
    m = np.max(a)
    return m + np.log(np.sum(np.exp(a - m)))


def coloc(d1, d2, W1, W2, p1=1e-4, p2=1e-4, p12=5e-6, window=None):
    j = d1.join(d2, lsuffix="_1", rsuffix="_2", how="inner")
    if window is not None:
        j = j[np.abs(panel.loc[j.index, "position"].values - P19) <= window]
    l1, l2 = labf(j.beta_1.values, j.se_1.values, W1), labf(j.beta_2.values, j.se_2.values, W2)
    L1, L2, L12 = lse(l1), lse(l2), lse(l1 + l2)
    a = L1 + L2
    lH3 = np.log(p1) + np.log(p2) + a + np.log1p(-np.exp(L12 - a)) if L12 < a else -np.inf
    v = np.array([0.0, np.log(p1) + L1, np.log(p2) + L2, lH3, np.log(p12) + L12])
    pp = np.exp(v - lse(v))
    return dict(nsnps=len(j), PP0=pp[0], PP1=pp[1], PP2=pp[2], PP3=pp[3], PP4=pp[4],
                top1=panel.loc[j.index[np.argmax(l1)], "rsid"], top2=panel.loc[j.index[np.argmax(l2)], "rsid"])


def sdY(d):
    """Trait SD implied by SE, allele frequency and N (median over variants), for MAGIC traits in mmol/L or %."""
    f = d.eaf2.clip(0.01, 0.99)
    v = (d.se ** 2) * 2 * f * (1 - f) * d.n
    v = v[np.isfinite(v)]
    return float(np.sqrt(np.median(v))) if len(v) else 1.0


def main():
    RES.mkdir(exist_ok=True)
    data = {n: load(n) for n in NAMES}
    for n, d in data.items():
        print(f"{n}: {len(d)} variants matched within +/-500 kb; G118S present: {GI in d.index}", flush=True)
        if GI not in d.index:
            raise SystemExit(f"G118S missing from {n}")

    # LD partners of G118S and the sign check on two GCK glucose-raising alleles
    r = R_all[GI]
    order = np.argsort(-np.abs(r))
    part = []
    for rs in ["rs1799884", "rs4607517", "rs2971669", "rs730497", "rs887687", "rs75267165", "rs35452727"]:
        for j in panel.index[panel.rsid == rs]:
            part.append(dict(kind="named", rsid=rs, position=int(panel.loc[j, "position"]), allele2=panel.loc[j, "allele2"],
                             r=float(r[j])))
    best = [j for j in order if j != GI][0]
    part.append(dict(kind="max_abs_r", rsid=panel.loc[best, "rsid"], position=int(panel.loc[best, "position"]),
                     allele2=panel.loc[best, "allele2"], r=float(r[best])))
    part.append(dict(kind="n_proxies_r2_gt_0.8", rsid="", position=0, allele2="",
                     r=float(sum(1 for j in range(len(r)) if j != GI and r[j] ** 2 > 0.8))))
    a = panel.index[panel.rsid == "rs1799884"][0]
    b = panel.index[panel.rsid == "rs4607517"][0]
    part.append(dict(kind="qc_r_rs1799884_rs4607517", rsid=f"{panel.loc[a, 'allele2']}/{panel.loc[b, 'allele2']}",
                     position=0, allele2="", r=float(R_all[a, b])))
    pd.DataFrame(part).to_csv(RES / "ld_partners.tsv", sep="\t", index=False, float_format="%.6g")

    cond, sigs, sel = [], [], {}
    for n in GLY:
        S, R, idx, z = stepwise(data[n])
        sel[n] = [idx[s] for s in S]
        gj = int(np.where(idx == GI)[0][0])
        cz = cond_z(z, R, S, gj)
        RSS = R[np.ix_(S, S)] + 1e-4 * np.eye(len(S))
        expected = z[gj] - cz * np.sqrt(max(1 - R[gj, S] @ np.linalg.solve(RSS, R[gj, S]), 1e-6))
        pred = R[:, S] @ np.linalg.solve(RSS, z[S])
        qc = float(np.corrcoef(z, pred)[0, 1])
        cond.append(dict(dataset=n, n_variants=len(idx), n_signals=len(S), G118S_z=z[gj], G118S_cond_z=cz,
                         G118S_cond_p=2 * norm.sf(abs(cz)), G118S_z_expected_from_LD=expected, qc_corr=qc))
        for k, s in enumerate(S):
            sigs.append(dict(dataset=n, order=k + 1, rsid=panel.loc[idx[s], "rsid"], pos19=int(panel.loc[idx[s], "position"]),
                             allele2=panel.loc[idx[s], "allele2"], z=z[s], r_with_G118S=R[s, gj]))
        print(f"{n}: {len(S)} signals; G118S z {z[gj]:.3f} -> conditional {cz:.3f} (expected from LD {expected:.3f}; QC {qc:.3f})", flush=True)
    pd.DataFrame(cond).to_csv(RES / "conditional_glycaemic.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(sigs).to_csv(RES / "gck_signals.tsv", sep="\t", index=False, float_format="%.6g")

    med, medivw, hrc = [], [], []
    for g, h in [("mvp_glu", "mvp_hr"), ("mvp_a1c", "mvp_hr"), ("ukb_glu", "ukb_pulse")]:
        dg, dh = data[g], data[h]
        ratio = dh.loc[GI, "beta"] / dg.loc[GI, "beta"]
        bs, ses, used = [], [], []
        for v in sel[g]:
            if v not in dh.index:
                print(f"WARN {panel.loc[v, 'rsid']} not in {h}; skipped")
                continue
            pred = ratio * dg.loc[v, "beta"]
            bh, sh = dh.loc[v, "beta"], dh.loc[v, "se"]
            med.append(dict(glycaemic=g, heart=h, rsid=panel.loc[v, "rsid"], allele2=panel.loc[v, "allele2"],
                            beta_glu=dg.loc[v, "beta"], beta_hr=bh, se_hr=sh, p_hr=2 * norm.sf(abs(bh / sh)), predicted_hr=pred,
                            obs_over_pred=bh / pred if pred != 0 else np.nan, ci_includes_pred=bool(bh - 1.96 * sh <= pred <= bh + 1.96 * sh)))
            if dg.loc[v, "beta"] != 0:
                bs.append(bh / dg.loc[v, "beta"])
                ses.append(abs(sh / dg.loc[v, "beta"]))
                used.append(v)
        w = 1 / np.array(ses) ** 2
        # The same estimate allowing for LD among the signals (generalized least squares; the heart-rate estimates of
        # two signals from one sample correlate by their LD r).
        bx, by, sy = dg.loc[used, "beta"].values, dh.loc[used, "beta"].values, dh.loc[used, "se"].values
        Oi = np.linalg.inv(np.outer(sy, sy) * R_all[np.ix_(used, used)])
        lo, hi = fieller(dh.loc[GI, "beta"], dh.loc[GI, "se"], dg.loc[GI, "beta"], dg.loc[GI, "se"])
        medivw.append(dict(glycaemic=g, heart=h, ivw_ratio=float((np.array(bs) * w).sum() / w.sum()), ivw_se=float(w.sum() ** -0.5),
                           ivw_ld_ratio=float((bx @ Oi @ by) / (bx @ Oi @ bx)), ivw_ld_se=float((bx @ Oi @ bx) ** -0.5),
                           G118S_ratio=ratio, G118S_ratio_lo95=lo, G118S_ratio_hi95=hi, n_signals=len(bs)))
        idx = dh.index.values
        z = dh.z.values
        Rh = R_all[np.ix_(idx, idx)]
        pos = {v: k for k, v in enumerate(idx)}
        Sh = [pos[v] for v in sel[g] if v in pos]
        czh = cond_z(z, Rh, Sh, pos[GI])
        hrc.append(dict(heart=h, conditioned_on=g, n_signals=len(Sh), G118S_z=z[pos[GI]], G118S_cond_z=czh,
                        G118S_cond_p=2 * norm.sf(abs(czh))))
        print(f"{h} | {g} signals: ratio {ratio:.3f}; G118S heart-rate z {z[pos[GI]]:.3f} -> {czh:.3f} (p {2 * norm.sf(abs(czh)):.3g})", flush=True)
    pd.DataFrame(med).to_csv(RES / "mediation.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(medivw).to_csv(RES / "mediation_ivw.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(hrc).to_csv(RES / "hr_conditional.tsv", sep="\t", index=False, float_format="%.6g")

    col = []
    for h in HR:
        for g in GLY:
            Wg = (0.15 * sdY(data[g])) ** 2 if g.startswith("magic") else 0.15 ** 2
            for win in [250000, 75000]:
                for p12 in [5e-6, 1e-5]:
                    c = coloc(data[h], data[g], 0.15 ** 2, Wg, p12=p12, window=win)
                    c.update(heart=h, glycaemic=g, conditional=False, window_kb=win // 1000, p12=p12)
                    col.append(c)
            dg = data[g]
            idx = dg.index.values
            z = dg.z.values
            Rg = R_all[np.ix_(idx, idx)]
            pos = {v: k for k, v in enumerate(idx)}
            S = [pos[v] for v in sel[g]]
            czf = np.array([cond_z(z, Rg, S, j, return_factor=True) if j not in S else (0.0, 1.0) for j in range(len(idx))])
            cz = czf[:, 0]
            dgc = dg.copy()
            dgc["se"] = dgc.se / czf[:, 1]      # conditional standard error
            dgc["beta"] = cz * dgc.se
            dgc["z"] = cz
            dgc = dgc.drop(index=[idx[s] for s in S])
            for win in [250000, 75000]:
                c = coloc(data[h], dgc, 0.15 ** 2, Wg, p12=5e-6, window=win)
                c.update(heart=h, glycaemic=g, conditional=True, window_kb=win // 1000, p12=5e-6)
                col.append(c)
    col = pd.DataFrame(col)[["heart", "glycaemic", "conditional", "window_kb", "p12", "nsnps", "PP0", "PP1", "PP2", "PP3", "PP4", "top1", "top2"]]
    col.to_csv(RES / "coloc.tsv", sep="\t", index=False, float_format="%.6g")
    print(col.groupby(["heart", "conditional"])[["PP3", "PP4"]].agg(["min", "max"]).to_string())


if __name__ == "__main__":
    main()
