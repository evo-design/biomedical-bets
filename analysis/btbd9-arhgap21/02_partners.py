"""Step 2: BTBD9 and ARHGAP21 in HAP1 genetic-interaction profiles and DepMap fitness effects.

Panels: HAP1 profiles; discovery and held-out lines (adjusted, as in 01_prepare.py); all 1,047 panel lines adjusted
together; and unadjusted gene effects in all DepMap lines (pairwise-complete Pearson). Partner ranks and extreme
partners in DepMap use every protein-coding gene measured in more than 98% of discovery lines; the joint-neighbor lists
of the HAP1, discovery, and held-out panels use the genes measured in both datasets so that they can be intersected. For each panel the script
records the BTBD9-ARHGAP21 correlation, each gene's partner ranks on other chromosomes for a list of genes of interest,
the ten strongest positive and negative partners, the BTBD9-ARHGAP21 partial correlation given MYO9B, the correlation
after adding the BACURD adaptor genes TNFAIP1, KCTD10, and KCTD13 as covariates, and the top-100 joint neighbors.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (controls, depmap_genes, hgnc, joint, load_tables, panels, scale, tdist_p,  # noqa: E402
                    write_tsv)

A_, B_ = "BTBD9", "ARHGAP21"
FOCAL = [A_, B_]
GOI = ["MYO9B", "KCTD10", "KCTD13", "TNFAIP1", "CUL3", "RHOA", "RIC8A", "DAPK3", "ARHGAP35", "ARHGAP5", "AMOT",
       "KIRREL1", "CTNNA1", "LATS2", "PDCD10", "SPTAN1", "CDC42", "RND3", "IMPDH2"]
BACURD = ["TNFAIP1", "KCTD10", "KCTD13"]


def main():
    m, x, u, k = load_tables()
    h, _ = hgnc()
    chrom = h["chr"]
    kd = depmap_genes(m, x)
    print("genes: both datasets", len(k), "DepMap", len(kd), flush=True)
    mats = panels(m, x, u, k)                      # HAP1 and DepMap on the shared genes (joint lists)
    dmat = {}                                      # DepMap on all its well-measured genes (partner ranks)
    for grp in ("discovery", "holdout"):
        w = m[m.group == grp]
        dmat[grp] = scale(x.loc[w.index, kd].rank(pct=True).fillna(0.5), controls(w))
    dmat["adjusted_all"] = scale(x.loc[m.index, kd].rank(pct=True).fillna(0.5), controls(m))
    dfs = {"HAP1": mats["HAP1"].shape[0] - 2}
    for grp in ("discovery", "holdout"):
        w = m[m.group == grp]
        dfs[grp] = len(w) - np.linalg.matrix_rank(controls(w)) - 1
    dfs["adjusted_all"] = len(m) - np.linalg.matrix_rank(controls(m)) - 1
    ns = {"HAP1": mats["HAP1"].shape[0], "discovery": int((m.group == "discovery").sum()),
          "holdout": int((m.group == "holdout").sum()), "adjusted_all": len(m)}

    corr = {}
    for tag in ("HAP1", "discovery", "holdout", "adjusted_all"):
        mat, kk = (mats[tag], k) if tag == "HAP1" else (dmat[tag], kd)
        idx = kk.get_indexer(FOCAL + ["MYO9B"])
        corr[tag] = pd.DataFrame((mat[:, idx].T @ mat).T, index=kk, columns=FOCAL + ["MYO9B"])
    xa = x[kd]
    corr["raw_all"] = pd.DataFrame({g: xa.corrwith(xa[g]) for g in FOCAL + ["MYO9B"]})
    ns["raw_all"] = int(xa[FOCAL].notna().all(axis=1).sum())
    dfs["raw_all"] = ns["raw_all"] - 2

    pairs, ranks, ext = [], [], []
    for tag, c in corr.items():
        for a in FOCAL:
            off = c[a][(chrom.reindex(c.index) != chrom[a]).to_numpy()].drop(index=a, errors="ignore")
            for b in [g for g in FOCAL + GOI if g != a and g in c.index]:
                v = float(c.at[b, a])
                ranks.append(dict(panel=tag, gene=a, partner=b, r=v, rank_top=int((off > v).sum() + 1),
                                  rank_bottom=int((off < v).sum() + 1), partners=len(off)))
            for pos, (g, v) in enumerate(off.sort_values(ascending=False).head(10).items(), 1):
                ext.append(dict(panel=tag, gene=a, end="top", pos=pos, partner=g, r=v))
            for pos, (g, v) in enumerate(off.sort_values().head(10).items(), 1):
                ext.append(dict(panel=tag, gene=a, end="bottom", pos=pos, partner=g, r=v))
        v = float(c.at[B_, A_])
        pairs.append(dict(panel=tag, a=A_, b=B_, r=v, n=ns[tag], df=dfs[tag], p=tdist_p(v, dfs[tag])))
        rab, ram, rbm = v, float(c.at["MYO9B", A_]), float(c.at["MYO9B", B_])
        pairs.append(dict(panel=tag, a=A_, b=B_ + "|MYO9B", r=(rab - ram * rbm) / np.sqrt((1 - ram ** 2) * (1 - rbm ** 2)),
                          n=ns[tag], df=dfs[tag] - 1, p=np.nan))
    # all adjusted lines with the three BACURD adaptor genes as further covariates
    cb = np.column_stack([controls(m), x.loc[m.index, BACURD].rank(pct=True).fillna(0.5).to_numpy()])
    print("missing BACURD effects:", int(x.loc[m.index, BACURD].isna().sum().sum()), flush=True)
    v = scale(x.loc[m.index, FOCAL].rank(pct=True).fillna(0.5), cb)
    df = len(m) - np.linalg.matrix_rank(cb) - 1
    r = float(v[:, 0] @ v[:, 1])
    pairs.append(dict(panel="adjusted_all_bacurd", a=A_, b=B_, r=r, n=len(m), df=df, p=tdist_p(r, df)))

    # top-100 joint neighbors (genes on chromosomes 6 and 10 excluded)
    jl = []
    tops = {}
    for tag in ("HAP1", "discovery", "holdout"):
        co = joint(mats[tag], k, chrom, A_, B_)
        tops[tag] = co.head(100)
        for g, row in co.head(100).iterrows():
            jl.append(dict(panel=tag, gene=g, rank=int(row["rank"]), r_BTBD9=row.r_a, r_ARHGAP21=row.r_b))
    c = corr["raw_all"]
    co = c[FOCAL].rename(columns={A_: "r_a", B_: "r_b"})
    co = co[~chrom.reindex(co.index).isin([chrom[A_], chrom[B_]]).to_numpy()]
    co["score"] = co[["r_a", "r_b"]].min(axis=1)
    co["rank"] = co.score.rank(ascending=False, method="min").astype(int)
    co = co.sort_values(["rank", "r_a"], ascending=[True, False])
    tops["raw_all"] = co.head(100)
    for g, row in co.head(100).iterrows():
        jl.append(dict(panel="raw_all", gene=g, rank=int(row["rank"]), r_BTBD9=row.r_a, r_ARHGAP21=row.r_b))
    three = sorted(set(tops["HAP1"].index) & set(tops["discovery"].index) & set(tops["holdout"].index))
    uni = {tag: int(len(joint(mats[tag], k, chrom, A_, B_))) for tag in ("HAP1", "discovery", "holdout")}
    uni["raw_all"] = int(len(co))
    print("three-panel joint neighbors:", three, flush=True)

    # every off-chromosome HAP1 partner of BTBD9 (for the ranked profile), and gene-effect sizes in DepMap
    c = corr["HAP1"]
    prof = c[A_][(chrom.reindex(c.index) != chrom[A_]).to_numpy()].drop(index=A_, errors="ignore").sort_values()
    write_tsv(pd.DataFrame({"partner": prof.index, "r": prof.values,
                            "rank_bottom": range(1, len(prof) + 1)}), "hap1_btbd9_profile.tsv")
    eff = [dict(gene=g, lines=int(x[g].notna().sum()), mean=float(x[g].mean()), sd=float(x[g].std()),
                below_minus_half=int((x[g] < -0.5).sum())) for g in FOCAL + ["MYO9B", "RHOA"]]
    write_tsv(pd.DataFrame(eff), "effect_sizes.tsv")
    print(pd.DataFrame(eff).round(3).to_string(index=False))
    write_tsv(pd.DataFrame(pairs), "pairs.tsv")
    write_tsv(pd.DataFrame(ranks), "partner_ranks.tsv")
    write_tsv(pd.DataFrame(ext), "extreme_partners.tsv")
    write_tsv(pd.DataFrame(jl), "joint_top100.tsv")
    write_tsv(pd.DataFrame([dict(sets="HAP1&discovery&holdout", n=len(three), genes=";".join(three))]
                           + [dict(sets=f"universe:{t}", n=n, genes="") for t, n in uni.items()]),
              "joint_overlap.tsv")
    print(pd.DataFrame(pairs).round(4).to_string(index=False))
    e = pd.DataFrame(ext)
    for tag in corr:
        for a in FOCAL:
            for end in ("top", "bottom"):
                s = e[(e.panel == tag) & (e.gene == a) & (e.end == end)]
                print(tag, a, end, ", ".join(f"{p} {v:.3f}" for p, v in zip(s.partner, s.r)))


if __name__ == "__main__":
    main()
