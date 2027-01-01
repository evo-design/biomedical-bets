"""Step 05. Gain and loss of whole chromosomes in human blastocysts: do responsive poison exons follow copy number?

Data: recount3 SRP147923, RNA-seq of 101 human blastocysts that are euploid or carry one autosomal monosomy or trisomy
(every autosome) or a sex-chromosome aneuploidy. For a junction on autosome c, embryos with trisomy c have three copies
of its gene, embryos with monosomy c have one, and all other embryos have two.

Junction classes come from steps 01 and 03b (defined from HeLa and CCLE data only): CCLE copy-number-responsive NSE
junctions (empirical FDR 5%), other NSE junctions, and NMD-insensitive control junctions. For each class, reads are
pooled within each copy-number group for each junction, and a Mantel-Haenszel odds ratio (strata = junctions, junctions
with >= 1 read in each compared group) compares three copies with two and one copy with two.
Null: each junction is given the karyotype groups of a randomly chosen other autosome (1,000 seeded draws), which keeps
embryo-level differences in depth and NMD but breaks the link to the junction's own chromosome.

Outputs: results/blastocyst_classes.tsv, results/blastocyst_son.tsv
"""
import re

import numpy as np
import pandas as pd

from common import BIG, RES, read_md, jid

P = "SRP147923"
SEED = 7
DRAWS = 1000
AUTOS = [f"chr{i}" for i in range(1, 23)]


def mh_logor(a, b, c, d):
    """Mantel-Haenszel log odds ratio over strata (arrays), with the Robins-Breslow-Greenland standard error."""
    n = a + b + c + d
    R, S = a * d / n, b * c / n
    PP, QQ = (a + d) / n, (b + c) / n
    r, s = R.sum(), S.sum()
    if r <= 0 or s <= 0:
        return np.nan, np.nan
    var = (PP * R).sum() / (2 * r ** 2) + ((PP * S + QQ * R).sum()) / (2 * r * s) + (QQ * S).sum() / (2 * s ** 2)
    return float(np.log(r / s)), float(np.sqrt(var))


def main():
    z = np.load(BIG / "counts" / f"{P}.npz")
    md = read_md(P)
    md["k"] = md.sample_attributes.str.extract(r"genotype/variation;;([^|]+)")[0]
    rail = pd.Series(np.arange(len(z["rail_id"])), index=z["rail_id"])
    md = md[md.rail_id.isin(rail.index)].copy()
    md["col"] = rail[md.rail_id.to_numpy()].to_numpy()
    md = md.sort_values("col")
    tri = {c: md[md.k == f"Trisomy {c[3:]}"].col.to_numpy() for c in AUTOS}
    mono = {c: md[md.k == f"Monosomy {c[3:]}"].col.to_numpy() for c in AUTOS}
    print("embryos:", len(md), "| karyotypes:", md.k.value_counts().to_dict(), flush=True)
    NUM, DEN = z["NUM"].astype(float), z["DEN"].astype(float)
    jids = z["jid"]
    chrom = np.array([j.split(":")[0] for j in jids])
    T = pd.read_csv(RES / "nmd_junctions.tsv", sep="\t")
    T["jid"] = jid(T)
    resp = set(pd.read_csv(RES / "ccle_responsive.tsv", sep="\t").jid)
    setmap = dict(zip(T.jid, T.set))
    cls = np.array(["responsive" if j in resp else ("nse_other" if setmap.get(j) == "NSE" else
                    ("control" if setmap.get(j) == "CTRL" else "other")) for j in jids])
    allcols = md.col.to_numpy()

    def groups(c):
        g3, g1 = tri[c], mono[c]
        g2 = np.setdiff1d(allcols, np.concatenate([g3, g1]))
        return g1, g2, g3

    G = {c: groups(c) for c in AUTOS}

    def stat(idx, assign):
        """MH log OR (gain vs 2, loss vs 2) for junction indices idx with chromosome assignment assign."""
        out = {}
        for lab, which in (("gain", 2), ("loss", 0)):
            A, B, C, D = [], [], [], []
            for c in AUTOS:
                ii = idx[assign[idx] == c]
                if len(ii) == 0:
                    continue
                g = G[c]
                n_x, d_x = NUM[ii][:, g[which]].sum(1), DEN[ii][:, g[which]].sum(1)
                n_2, d_2 = NUM[ii][:, g[1]].sum(1), DEN[ii][:, g[1]].sum(1)
                ok = (d_x > 0) & (d_2 > 0)
                A.append(n_x[ok]); B.append(d_x[ok] - n_x[ok]); C.append(n_2[ok]); D.append(d_2[ok] - n_2[ok])
            a, b, c_, d = (np.concatenate(v) if v else np.array([]) for v in (A, B, C, D))
            # 0.5 continuity correction only for strata with a zero cell
            zc = (a == 0) | (b == 0) | (c_ == 0) | (d == 0)
            a, b, c_, d = a + 0.5 * zc, b + 0.5 * zc, c_ + 0.5 * zc, d + 0.5 * zc
            lo, se = mh_logor(a, b, c_, d)
            out[lab] = (lo, se, len(a), float((a - 0.5 * zc).sum()))
        return out

    rng = np.random.default_rng(SEED)
    rows = []
    for k in ["responsive", "nse_other", "control"]:
        idx = np.where((cls == k) & np.isin(chrom, AUTOS))[0]
        obs = stat(idx, chrom)
        null_gain, null_loss = [], []
        for _ in range(DRAWS):
            perm = {c: rng.choice([x for x in AUTOS if x != c]) for c in AUTOS}
            assign = np.array([perm.get(c, c) for c in chrom])
            s = stat(idx, assign)
            null_gain.append(s["gain"][0])
            null_loss.append(s["loss"][0])
        ng, nl = np.array(null_gain), np.array(null_loss)
        rows.append(dict(cls=k, junctions=len(idx),
                         gain_logor=obs["gain"][0], gain_se=obs["gain"][1], gain_strata=obs["gain"][2],
                         gain_reads=obs["gain"][3], gain_null_median=float(np.nanmedian(ng)),
                         gain_p_upper=float((np.sum(ng >= obs["gain"][0]) + 1) / (np.sum(np.isfinite(ng)) + 1)),
                         loss_logor=obs["loss"][0], loss_se=obs["loss"][1], loss_strata=obs["loss"][2],
                         loss_reads=obs["loss"][3], loss_null_median=float(np.nanmedian(nl)),
                         loss_p_lower=float((np.sum(nl <= obs["loss"][0]) + 1) / (np.sum(np.isfinite(nl)) + 1))))
    R = pd.DataFrame(rows)
    R.to_csv(RES / "blastocyst_classes.tsv", sep="\t", index=False, float_format="%.6g")
    print(R.to_string(), flush=True)
    si = np.where(jids == "chr21:33572631-33573307:+")[0][0]
    g1, g2, g3 = G["chr21"]
    son = pd.DataFrame([dict(copies=c, embryos=len(g), exit=NUM[si, g].sum(), den=DEN[si, g].sum())
                        for c, g in ((1, g1), (2, g2), (3, g3))])
    son["share"] = son.exit / son.den
    son.to_csv(RES / "blastocyst_son.tsv", sep="\t", index=False, float_format="%.6g")
    print(son.to_string(), flush=True)


if __name__ == "__main__":
    main()
