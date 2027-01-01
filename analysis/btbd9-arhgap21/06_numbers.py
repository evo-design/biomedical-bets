"""Step 6: collect every number shown on the page into numbers.json (rounding done here)."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import A, read_tsv  # noqa: E402

VERSIONS = ["HAP1", "discovery", "holdout", "adjusted_all", "raw_all"]


def r3(v):
    return round(float(v), 3)


def g2(v):
    return float(f"{v:.2g}")


def main():
    out = {}
    c = read_tsv("counts.tsv").set_index("item").value
    out["counts"] = {k: int(v) for k, v in c.items()}

    p = read_tsv("pairs.tsv")
    out["pair"] = {}
    for _, r in p.iterrows():
        key = r.panel if r.b == "ARHGAP21" else f"{r.panel}|MYO9B"
        d = {"r": r3(r.r), "n": int(r.n), "df": int(r.df)}
        if r.p == r.p:
            d["p"] = g2(r.p)
        out["pair"][key] = d

    rk = read_tsv("partner_ranks.tsv")
    out["ranks"] = {v: {f"{r.gene}-{r.partner}": {"r": r3(r.r), "rank": int(r.rank_top), "rank_bottom": int(r.rank_bottom),
                                                  "of": int(r.partners)}
                        for _, r in rk[rk.panel == v].iterrows()} for v in VERSIONS}

    ex = read_tsv("extreme_partners.tsv")
    out["extremes"] = {f"{v}:{g}:{e}": [[r.partner, r3(r.r)] for _, r in grp.sort_values("pos").iterrows()]
                       for (v, g, e), grp in ex.groupby(["panel", "gene", "end"])}

    jl = read_tsv("joint_top100.tsv")
    out["joint_top"] = {v: [[r.gene, int(r["rank"])] for _, r in grp.sort_values("rank").head(12).iterrows()]
                        for v, grp in jl.groupby("panel")}
    ov = read_tsv("joint_overlap.tsv").set_index("sets")
    out["joint_overlap"] = {k: {"n": int(r.n), "genes": r.genes if isinstance(r.genes, str) else ""}
                            for k, r in ov.iterrows()}

    re_ = read_tsv("reactome_focus.tsv")
    out["reactome"] = {f"{r.panel}:{r['name']}": {"hits": int(r.hits), "size": int(r["size"]),
                                                  "expected": round(float(r.expected), 2), "p": g2(r.p), "q": g2(r.q),
                                                  "genes": r.genes, "universe": int(r.universe)}
                       for _, r in re_.iterrows()}
    full = read_tsv("reactome.tsv")
    out["reactome_tested"] = {v: {"sets": int(len(g)), "q_below_0.05": int((g.q < 0.05).sum())}
                              for v, g in full.groupby("panel")}

    rn = read_tsv("rnai.tsv")
    rc = read_tsv("rnai_counts.tsv").iloc[0]
    out["rnai"] = {"lines": int(rc.lines), "btbd9_lines": int(rc.btbd9_lines), "partners": int(rc.partners),
                   "pairs": {f"{r.version}:{r.partner}": {"r": r3(r.r), "n": int(r.n), "p": g2(r.p),
                                                         **({"rank": int(r.rank_top), "rank_bottom": int(r.rank_bottom)}
                                                            if r.rank_top == r.rank_top else {})}
                             for _, r in rn.iterrows()}}

    sc = read_tsv("hap1_screens.tsv")
    out["screens"] = {f"{r.gene}:{r.screen}": {"score": r3(r.score), "rank_most_negative": int(r.rank_most_negative),
                                               "of": int(r.screens)} for _, r in sc.iterrows()}
    allsc = read_tsv("hap1_screen_scores.tsv").dropna(subset=["BTBD9", "ARHGAP21"])
    out["screen_level_r"] = r3(allsc[["BTBD9", "ARHGAP21"]].corr().iloc[0, 1])
    out["screens_n"] = int(len(allsc))

    e = read_tsv("effect_sizes.tsv").set_index("gene")
    out["effects"] = {g: {"lines": int(r.lines), "mean": r3(r["mean"]), "sd": r3(r.sd),
                          "below_minus_half": int(r.below_minus_half)} for g, r in e.iterrows()}

    bp = read_tsv("bioplex.tsv")
    out["bioplex"] = [dict(cell=r.cell, gene=r.gene, partner=r.partner, pInt=round(r.pInt, 3)) for _, r in bp.iterrows()]

    (A / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(json.dumps(out["pair"], indent=0))


if __name__ == "__main__":
    main()
