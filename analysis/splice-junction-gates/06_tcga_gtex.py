#!/usr/bin/env python3
"""Tumour recurrence and normal-tissue absence at matched depth (TCGA primary tumours versus GTEx v8).

For each target junction, share = j / (j + host) per sample, where host is a canonical junction of the same gene
(for d16HER2 the mean of the two exon 16 inclusion junctions). A positive call (>= 2 junction reads) floors a sample's
share at 2 / (2 + host), so among shallow samples only high shares are seen, and the median over all positives is
pulled up by them. The tumour share s_T is therefore measured among positive TCGA primary tumours (>= 2 junction reads,
>= 20 host reads) sequenced deeply enough to detect it: s_T is the median share among positives with at least D host
reads, where D is the smallest depth at which a sample with D host reads shows >= 2 junction reads with probability
>= 0.9 at that median, keeping at least 20 positives (tumour_share below). A sample is well-powered when
P(>= 2 junction reads) >= 0.9 at s_T given its host reads (Poisson). Expected GTEx positives if normal tissue spliced like tumours =
sum of P(>= 2 reads) over GTEx samples; O/E = observed / expected with an exact Poisson interval on the observed
count. Pooled share = sum(j) / sum(j + host) over a sample set; the GTEx / TCGA ratio of pooled shares gets a
bootstrap interval (2,000 resamples of samples within each compilation, seed 20261224).

RAC1 host. The MANE exon 4 -> 5 junction is identical over 2 x 38 nt to the RAC1P2 processed pseudogene
(results/rac1_pseudogene_identity.tsv), so its reads can be lost as multi-mappers. The main host for RAC1 is
therefore exon 5 -> 6 (one mismatch to the closest pseudogene); exon 4 -> 5 is kept as a sensitivity analysis."""
import numpy as np
import pandas as pd
from scipy.stats import poisson
from sjg import EXCLUDE_GTEX, INTER, MIN_READS, POWER, RES, meta, poisson_ci, tcga_one_per_patient, wide, write_json

TGT = {  # target: (locus, {host label: [junctions]}, extra junctions kept for later steps)
    "RAC1_nj": ("RAC1", {"e5e6": ["RAC1_e5_e6"], "e4e5": ["RAC1_e4_e5"]},
                ["RAC1_e3_e3b", "RAC1_e3b_e4", "RAC1_e3_e4", (6398678, 6400125), (6400189, 6402002)]),
    "TPM1_nj": ("TPM1", {"e2e3": ["TPM1_e2_e3"]}, ["TPM1_e2a_e3", (63048708, 63056984)]),
    "SEPTIN9_nj": ("SEPTIN9", {"e9e10": ["SEPTIN9_e9_e10"]}, []),
    "EGFRvIII": ("EGFR", {"e1e2": ["EGFR_e1_e2"]}, []),
    "d16HER2": ("ERBB2", {"inc": ["ERBB2_inc1", "ERBB2_inc2"]}, []),
}
MAIN = {"RAC1_nj": "e5e6", "TPM1_nj": "e2e3", "SEPTIN9_nj": "e9e10", "EGFRvIII": "e1e2", "d16HER2": "inc"}
SEED = 20261224

tm = tcga_one_per_patient(meta("tcgav2"))
gm = meta("gtexv2")
gm = gm[~gm.tissue_detail.isin(EXCLUDE_GTEX)].reset_index(drop=True)


def p_k(host, share, k):
    lam = np.asarray(host, float) * share / (1.0 - share)
    return poisson.sf(k - 1, lam)


def r_min(share, power, k):
    r = 1
    while p_k(r, share, k) < power:
        r += 1
    return r


MIN_POS_SHARE = 20  # positives kept, at least, when s_T is measured among the deepest positive tumours


def tumour_share(tu, target, h, k=MIN_READS, power=POWER):
    """Median share among positive tumours sequenced deeply enough to detect it.

    Returns (s_T, D, positives used, whether D met the power condition). D is the smallest host depth, over the host
    depths of the positive tumours, such that the positives with >= D host reads have a median share s at which a
    sample with D host reads shows >= k junction reads with probability >= power, keeping >= MIN_POS_SHARE positives
    (all of them when there are fewer). If no depth meets the condition (the deepest positives are still too shallow
    for their median share), the depth that comes closest is used and a warning is printed."""
    pos = tu[(tu[target] >= k) & (tu[h] >= 20)]
    if len(pos) == 0:
        raise ValueError(f"{target} {h}: no positive tumours")
    sh = (pos[target] / (pos[target] + pos[h])).to_numpy(float)
    hh = pos[h].to_numpy(float)
    keep = min(MIN_POS_SHARE, len(pos))
    best = None
    for depth in np.unique(hh):
        m = hh >= depth
        if m.sum() < keep:
            break
        s = float(np.median(sh[m]))
        p = float(p_k(depth, s, k))
        if p >= power:
            return s, float(depth), int(m.sum()), True
        if best is None or p > best[3]:
            best = (s, float(depth), int(m.sum()), p)
    print(f"warning: {target} {h}: no depth gives power {power} at the median share of the positives that deep; "
          f"closest: depth {best[1]:g}, {best[2]} positives, share {best[0]:.6g}, power {best[3]:.3f}", flush=True)
    return best[0], best[1], best[2], False


def table(target):
    locus, hosts, extra = TGT[target]
    hj = sorted({j for v in hosts.values() for j in v})
    t = wide("tcgav2", locus, [target] + hj + extra, tm.rail_id).reset_index()
    t = t.merge(tm[["rail_id", "kind", "type", "patient", "barcode"]], on="rail_id")
    g = wide("gtexv2", locus, [target] + hj + extra, gm.rail_id).reset_index()
    g = g.merge(gm[["rail_id", "donor", "tissue", "tissue_detail"]], on="rail_id")
    for d in (t, g):
        for lab, js in hosts.items():
            d[f"host_{lab}"] = d[js].mean(axis=1)
    return t, g


SHARE = {}  # (target, host, dropped type, read threshold, power) -> tumour_share(...), computed once


def summarise(target, t, g, lab, k=MIN_READS, power=POWER, scale=1.0, drop_type=None):
    h = f"host_{lab}"
    tu = t[t.kind == "tumour"]
    if drop_type:
        tu = tu[tu.type != drop_type]
    # the tumour share is re-estimated for each read threshold and power setting (positives need k reads, and the
    # depth D is the one giving that power at k reads)
    key = (target, lab, drop_type, k, power)
    if key not in SHARE:
        SHARE[key] = tumour_share(tu, target, h, k=k, power=power)
    sT, depth, npos, met = SHARE[key]
    sT *= scale
    R = r_min(sT, power, k)
    out = dict(target=target, host=lab, s_T=sT, n_pos_for_sT=npos, s_T_depth=depth, s_T_power_met=met, R=R)
    for name, d in [("tcga_tumour", tu), ("tcga_normal", t[t.kind == "normal"]), ("gtex", g)]:
        wp = d[h] >= R
        pos = d[target] >= k
        out.update({f"{name}_n": len(d), f"{name}_pos": int(pos.sum()), f"{name}_n_wp": int(wp.sum()),
                    f"{name}_pos_wp": int((pos & wp).sum())})
        out[f"{name}_prev_wp"] = out[f"{name}_pos_wp"] / max(out[f"{name}_n_wp"], 1)
        out[f"{name}_pooled"] = float(d[target].sum() / (d[target].sum() + d[h].sum()))
        if name != "gtex":  # the same observed / expected for the TCGA sets, for comparison
            out[f"{name}_expected"] = float(p_k(d[h].values, sT, k).sum())
            out[f"{name}_oe"] = out[f"{name}_pos"] / out[f"{name}_expected"]
    exp = float(p_k(g[h].values, sT, k).sum())
    obs = out["gtex_pos"]
    lo, hi = poisson_ci(obs)
    out.update(gtex_expected=exp, gtex_oe=obs / exp, gtex_oe_lo=lo / exp, gtex_oe_hi=hi / exp)
    return out


def pooled_ratio(target, t, g, lab, n=2000):
    h = f"host_{lab}"
    tu = t[t.kind == "tumour"]
    rng = np.random.default_rng(SEED)
    jt, ht, jg, hg = (tu[target].values, tu[h].values, g[target].values, g[h].values)
    r = []
    for _ in range(n):
        a = rng.integers(0, len(jt), len(jt))
        b = rng.integers(0, len(jg), len(jg))
        st = jt[a].sum() / (jt[a].sum() + ht[a].sum())
        sg = jg[b].sum() / (jg[b].sum() + hg[b].sum())
        r.append(sg / st)
    return np.percentile(r, [2.5, 97.5])


def boot_pooled(j, h, n=2000):
    rng = np.random.default_rng(SEED)
    out = []
    for _ in range(n):
        i = rng.integers(0, len(j), len(j))
        a, b = j[i].sum(), h[i].sum()
        out.append(a / (a + b) if a + b else np.nan)
    return [float(v) for v in np.nanpercentile(out, [2.5, 97.5])]


rows, sens, loo, bytype, bytissue = [], [], [], [], []
for target, (locus, hosts, extra) in TGT.items():
    t, g = table(target)
    keep = ["rail_id", target] + [c for c in t.columns if c.startswith("host_")] + \
        [c if isinstance(c, str) else f"{c[0]}-{c[1]}" for c in extra]
    t[keep + ["kind", "type", "patient", "barcode"]].to_parquet(INTER / f"tcga_{target}.parquet", index=False)
    g[keep + ["tissue", "tissue_detail"]].to_parquet(INTER / f"gtex_{target}.parquet", index=False)
    for lab in hosts:
        s = summarise(target, t, g, lab)
        s["gtex_over_tcga_pooled"] = s["gtex_pooled"] / s["tcga_tumour_pooled"]
        s["ratio_lo"], s["ratio_hi"] = pooled_ratio(target, t, g, lab)
        for name, d in [("tcga_tumour", t[t.kind == "tumour"]), ("tcga_normal", t[t.kind == "normal"]),
                        ("gtex", g)]:
            s[f"{name}_pooled_lo"], s[f"{name}_pooled_hi"] = boot_pooled(d[target].values, d[f"host_{lab}"].values)
        rows.append(s)
    lab = MAIN[target]
    if target == "RAC1_nj":
        # GTEx samples are not independent (several tissues per donor), and GTEx includes cultured cells: the same
        # observed / expected with a donor-level bootstrap (2,000 resamples of donors), and over primary tissues only
        h = f"host_{lab}"
        s0 = summarise(target, t, g, lab)
        p = p_k(g[h].values, s0["s_T"], MIN_READS)
        pos = (g[target] >= MIN_READS).to_numpy()
        if g.donor.isna().any():
            raise SystemExit("GTEx samples without a donor ID")
        dd = pd.DataFrame({"donor": g.donor.values, "o": pos.astype(int), "e": p}).groupby("donor").sum()
        O, E = dd.o.to_numpy(), dd.e.to_numpy()
        rng = np.random.default_rng(SEED)
        boot = []
        for _ in range(2000):
            i = rng.integers(0, len(dd), len(dd))
            boot.append(O[i].sum() / E[i].sum())
        cells = g.tissue_detail.str.startswith("Cells - ").to_numpy()
        e_prim = float(p[~cells].sum())
        lo_p, hi_p = poisson_ci(int(pos[~cells].sum()))
        write_json(RES / "numbers_gtex_donors.json", dict(
            gtex_n=int(len(g)), gtex_donors=int(g.donor.nunique()), gtex_pos=int(pos.sum()),
            gtex_pos_donors=int(g.donor[pos].nunique()), gtex_oe=float(pos.sum() / p.sum()),
            gtex_oe_donor_boot_lo=float(np.percentile(boot, 2.5)), gtex_oe_donor_boot_hi=float(np.percentile(boot, 97.5)),
            gtex_cells_n=int(cells.sum()), gtex_cells_pos=int(pos[cells].sum()),
            gtex_cells_fibroblast_pos=int((pos & (g.tissue_detail == "Cells - Cultured fibroblasts").to_numpy()).sum()),
            gtex_primary_n=int((~cells).sum()), gtex_primary_pos=int(pos[~cells].sum()), gtex_primary_expected=e_prim,
            gtex_primary_oe=float(pos[~cells].sum() / e_prim), gtex_primary_oe_lo=float(lo_p / e_prim),
            gtex_primary_oe_hi=float(hi_p / e_prim)))
    for k in (2, 3, 5):
        for pw in (0.8, 0.9, 0.95):
            for sc in (1.0, 0.25):
                s = summarise(target, t, g, lab, k=k, power=pw, scale=sc)
                sens.append(dict(target=target, host=lab, min_reads=k, power=pw, share_scale=sc, s_T=s["s_T"],
                                 R=s["R"], gtex_obs=s["gtex_pos"], gtex_expected=s["gtex_expected"],
                                 gtex_oe=s["gtex_oe"], gtex_oe_hi=s["gtex_oe_hi"], gtex_n_wp=s["gtex_n_wp"],
                                 gtex_pos_wp=s["gtex_pos_wp"]))
    for ty in sorted(t[t.kind == "tumour"].type.unique()):
        s = summarise(target, t, g, lab, drop_type=ty)
        loo.append(dict(target=target, dropped=ty, s_T=s["s_T"], gtex_oe=s["gtex_oe"], gtex_oe_hi=s["gtex_oe_hi"]))
    s = summarise(target, t, g, lab)
    R, sT, h = s["R"], s["s_T"], f"host_{lab}"
    tu = t[t.kind == "tumour"]
    for ty, d in tu.groupby("type"):
        wp = d[h] >= R
        pos = d[target] >= MIN_READS
        sh = (d[target] / (d[target] + d[h]))[pos & (d[h] >= 20)]
        bytype.append(dict(target=target, type=ty, n=len(d), n_wp=int(wp.sum()), pos_wp=int((pos & wp).sum()),
                           prev_wp=(pos & wp).sum() / max(wp.sum(), 1), pos_any=int(pos.sum()),
                           median_share_pos=float(sh.median()) if len(sh) else np.nan,
                           pooled=float(d[target].sum() / (d[target].sum() + d[h].sum()))))
    for ti, d in g.groupby("tissue_detail"):
        wp = d[h] >= R
        pos = d[target] >= MIN_READS
        bytissue.append(dict(target=target, tissue=ti, n=len(d), n_wp=int(wp.sum()), pos_wp=int((pos & wp).sum()),
                             pos_any=int(pos.sum()), expected=float(p_k(d[h].values, sT, MIN_READS).sum()),
                             pooled=float(d[target].sum() / (d[target].sum() + d[h].sum()))))
    print(target, "done", flush=True)

summ = pd.DataFrame(rows)
summ.to_csv(RES / "power_summary.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(sens).to_csv(RES / "power_sensitivity.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(loo).to_csv(RES / "power_leave_one_type_out.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(bytype).sort_values(["target", "type"]).to_csv(RES / "tcga_by_type.tsv", sep="\t", index=False,
                                                             float_format="%.6g")
pd.DataFrame(bytissue).sort_values(["target", "tissue"]).to_csv(RES / "gtex_by_tissue.tsv", sep="\t", index=False,
                                                                 float_format="%.6g")
print(summ.T.to_string())
