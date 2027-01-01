"""Step 4: BTBD9 and its partners in DEMETER2 combined RNAi screens.

Unadjusted: Pearson correlation across all lines with both genes measured; partners are genes measured in at least 100
lines together with BTBD9, on any chromosome. Adjusted: the 1,047-line DepMap panel restricted to lines with RNAi scores
for both genes, ranks residualized on the same lineage and covariate controls as the CRISPR panels.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DEP, controls, hgnc, load_tables, rnai, scale, tdist_p, write_tsv  # noqa: E402

PARTNERS = ["ARHGAP21", "MYO9B", "ARHGAP35", "RHOA", "KCTD10", "KCTD13", "TNFAIP1", "CUL3"]
MIN_LINES = 100


def main():
    h, _ = hgnc()
    t = rnai(h)
    print("RNAi", t.shape, flush=True)
    g = "BTBD9"
    sub = t.loc[t[g].notna()]
    keep = sub.columns[sub.notna().sum() >= MIN_LINES]
    r = sub[keep].corrwith(sub[g]).drop(g).dropna()
    rows = []
    for p in PARTNERS:
        if p not in r.index:
            print("not measured:", p)
            continue
        n = int((sub[g].notna() & sub[p].notna()).sum())
        rows.append(dict(version="unadjusted", gene=g, partner=p, r=float(r[p]), n=n, p=tdist_p(float(r[p]), n - 2),
                         rank_top=int((r > r[p]).sum() + 1), rank_bottom=int((r < r[p]).sum() + 1), partners=len(r)))
    # adjusted, within the DepMap panel
    m, _, _, _ = load_tables()
    names = pd.read_csv(DEP / "Model.csv", index_col=0)["CCLEName"]
    ri = t.copy()
    ri.index = ri.index.astype(str)
    cc = names.reindex(m.index)
    have = cc.isin(ri.index)
    mm = m[have.to_numpy()]
    vals = ri.reindex(cc[have].to_numpy())[[g, "ARHGAP21", "MYO9B"]].set_axis(mm.index)
    for p in ("ARHGAP21", "MYO9B"):
        w = mm.loc[vals[[g, p]].dropna().index]
        c = controls(w)
        v = scale(vals.loc[w.index, [g, p]].rank(pct=True), c)
        rr = float(v[:, 0] @ v[:, 1])
        df = len(w) - np.linalg.matrix_rank(c) - 1
        rows.append(dict(version="adjusted_panel", gene=g, partner=p, r=rr, n=len(w), p=tdist_p(rr, df),
                         rank_top=np.nan, rank_bottom=np.nan, partners=np.nan))
    out = pd.DataFrame(rows)
    write_tsv(out, "rnai.tsv")
    write_tsv(pd.DataFrame([dict(lines=t.shape[0], genes=t.shape[1], btbd9_lines=len(sub), partners=len(r),
                                 panel_lines_with_rnai=int(have.sum()))]), "rnai_counts.tsv")
    print(out.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
