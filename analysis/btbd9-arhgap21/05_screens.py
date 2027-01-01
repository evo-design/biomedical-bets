"""Step 5: BTBD9 and ARHGAP21 in single HAP1 query screens, and their BioPlex 3.0 co-purification partners.

All 298 screen scores of the two genes are written for the screen-level comparison (missing scores left missing).

Screens: the corrected qGI scores of BTBD9 and ARHGAP21 in the ACTB, ACTG1, RHOA, and CDC42 query screens of Data S8,
with each score's rank among the gene's 298 screen scores (1 = most negative).
BioPlex: interactions as published (293T and HCT116 networks), genes matched through Entrez IDs to HGNC symbols.
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, hgnc, read_s8, write_tsv  # noqa: E402

FOCAL = ["BTBD9", "ARHGAP21"]
QUERIES = ("ACTB_", "ACTG1_", "RHOA_", "CDC42_")


def main():
    g = read_s8()
    rows = []
    for gene in FOCAL:
        s = g.loc[gene]
        rk = s.rank(method="min")
        for c in [c for c in g.columns if c.startswith(QUERIES)]:
            rows.append(dict(gene=gene, screen=c, score=float(s[c]), rank_most_negative=int(rk[c]),
                             screens=int(s.notna().sum())))
    out = pd.DataFrame(rows)
    write_tsv(out, "hap1_screens.tsv")
    print(out.round(3).to_string(index=False))
    allsc = g.loc[FOCAL].T.rename_axis("screen").reset_index()
    allsc["query"] = allsc.screen.str.split("_").str[0]
    write_tsv(allsc, "hap1_screen_scores.tsv")
    both = allsc.dropna(subset=FOCAL)
    print("screens with both scores", len(both), "raw screen-level r", round(float(both[FOCAL].corr().iloc[0, 1]), 4))

    h, _ = hgnc()
    ent = h.reset_index().dropna(subset=["entrez_id"]).set_index("entrez_id").symbol
    rows = []
    for cell, fname in [("293T", "BioPlex_293T_Network_10K_Dec_2019.tsv"),
                        ("HCT116", "BioPlex_HCT116_Network_5.5K_Dec_2019.tsv")]:
        t = pd.read_csv(DL / "bioplex" / fname, sep="\t", dtype={"GeneA": str, "GeneB": str})
        t["a"] = t.GeneA.map(ent).fillna(t.SymbolA)
        t["b"] = t.GeneB.map(ent).fillna(t.SymbolB)
        for f in FOCAL:
            for _, r in t[(t.a == f) | (t.b == f)].iterrows():
                rows.append(dict(cell=cell, gene=f, partner=r.b if r.a == f else r.a, pInt=r.pInt))
    bp = pd.DataFrame(rows).sort_values(["gene", "cell", "partner"])
    write_tsv(bp, "bioplex.tsv")
    print(bp.to_string(index=False))


if __name__ == "__main__":
    main()
