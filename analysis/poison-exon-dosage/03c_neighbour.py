"""Step 03c. Own gene or co-gained neighbour? Joint copy-number models with a neighbour on the same chromosome.

Arm-level gains raise every gene on the arm, so a regulator elsewhere on the arm could drive a poison exon. For each
selected junction the step-03 model is refitted with two copy-number terms, the junction's own gene and a neighbour
whose midpoint lies closest to 3 Mb or to 15 Mb away (either side; skipped if the nearest candidate is more than 50%
off that distance), and the two Wald t values are compared.

Selection without bias (split sample): CCLE lines are split in half within lineage (seed 7). Junctions are selected in
one half (own-gene model, BH q < 0.05 within the NSE set, 0 < beta <= 10) and the joint models are fitted in the
other half only. Both directions are run. For SON the named chromosome 21 splicing-related genes U2AF1, SCAF4 and
DYRK1A are also tested, in all lines.

Outputs: results/neighbour_split.tsv (junction x direction x scale), results/neighbour_son.tsv
"""
import numpy as np
import pandas as pd
import scipy.stats as st

from common import RES, SON, MAX_BETA, ccle_design, fit_cn

SEED = 7
SCALES = [("3 Mb", 3e6), ("15 Mb", 15e6)]


def main():
    D = ccle_design()
    J, NUM, DEN, lin, base, cnd, G = (D[k] for k in ("J", "NUM", "DEN", "lin", "base", "cnd", "G"))
    G = G[G.gene.isin(cnd.columns)].drop_duplicates("gene").copy()
    G["mid"] = (G.start + G.end) / 2
    gpos = G.set_index("gene")
    rng = np.random.default_rng(SEED)
    half = np.zeros(len(lin), dtype=int)
    for L in sorted(set(lin)):
        idx = np.where(lin == L)[0]
        rng.shuffle(idx)
        half[idx[1::2]] = 1
    print(f"lines: half A {int((half == 0).sum())}, half B {int((half == 1).sum())}", flush=True)
    nse = np.where((J.set == "NSE").to_numpy())[0]
    rows = []
    for sel_h, lab in [(0, "A to B"), (1, "B to A")]:
        S, T = half == sel_h, half != sel_h
        sel = []
        for k in nse:
            g = J.gene.iat[k]
            if g not in cnd.columns:
                continue
            f = fit_cn(NUM[k], DEN[k], base, [cnd[g].to_numpy()], rows=S)
            if f is None:
                continue
            (b,), (t,), nl = f
            sel.append((k, g, b, t, 2 * st.t.sf(abs(t), max(nl - base.shape[1] - 1, 1))))
        A = pd.DataFrame(sel, columns=["k", "gene", "beta", "t", "p"])
        A["q"] = st.false_discovery_control(A.p.to_numpy())
        A = A[(A.q < 0.05) & (A.beta > 0) & (A.beta <= MAX_BETA)]
        print(f"{lab}: {len(A)} junctions in {A.gene.nunique()} genes selected", flush=True)
        for r in A.itertuples():
            g, k = r.gene, r.k
            x_own = cnd[g].to_numpy()
            f1 = fit_cn(NUM[k], DEN[k], base, [x_own], rows=T)
            t_own_only = f1[1][0] if f1 is not None else np.nan
            chrom, mid = gpos.loc[g, "chrom"], gpos.loc[g, "mid"]
            same = gpos[(gpos.chrom == chrom) & (gpos.index != g)]
            for scale, dist in SCALES:
                off = ((same.mid - mid).abs() - dist).abs()
                nb = off.idxmin()
                if off.loc[nb] > 0.5 * dist:
                    continue
                f2 = fit_cn(NUM[k], DEN[k], base, [x_own, cnd[nb].to_numpy()], rows=T)
                if f2 is None:
                    continue
                (b_o, b_n), (t_o, t_n), nl = f2
                rho = float(np.corrcoef(x_own[T & np.isfinite(x_own)], cnd[nb].to_numpy()[T & np.isfinite(x_own)])[0, 1])
                rows.append(dict(direction=lab, jid=J.jid.iat[k], gene=g, scale=scale, neighbour=nb,
                                 distance_mb=abs(gpos.loc[nb, "mid"] - mid) / 1e6, cn_correlation=rho, t_select=r.t,
                                 t_own_only=t_own_only, t_own=t_o, t_neighbour=t_n, own_wins=bool(t_o > t_n)))
    R = pd.DataFrame(rows).sort_values(["direction", "scale", "jid"]).reset_index(drop=True)
    R.to_csv(RES / "neighbour_split.tsv", sep="\t", index=False, float_format="%.6g")
    for (lab, scale), d in R.groupby(["direction", "scale"]):
        w = int(d.own_wins.sum())
        print(f"{lab} {scale}: own wins {w}/{len(d)} (binomial p {st.binomtest(w, len(d), 0.5, alternative='greater').pvalue:.2g}); "
              f"median CN correlation {d.cn_correlation.median():.2f}", flush=True)
    # SON with named chromosome 21 genes, all lines
    k = np.where(J.jid == f"{SON['chrom']}:{SON['exit'][0]}-{SON['exit'][1]}:{SON['strand']}")[0][0]
    x_own = cnd["SON"].to_numpy()
    out = []
    for nb in ["U2AF1", "SCAF4", "DYRK1A"]:
        (b_o, b_n), (t_o, t_n), nl = fit_cn(NUM[k], DEN[k], base, [x_own, cnd[nb].to_numpy()])
        fin = np.isfinite(x_own) & np.isfinite(cnd[nb].to_numpy())
        out.append(dict(neighbour=nb, distance_mb=abs(gpos.loc[nb, "mid"] - gpos.loc["SON", "mid"]) / 1e6,
                        cn_correlation=float(np.corrcoef(x_own[fin], cnd[nb].to_numpy()[fin])[0, 1]), n_lines=nl,
                        beta_own=b_o, t_own=t_o, beta_neighbour=b_n, t_neighbour=t_n))
    S = pd.DataFrame(out)
    S.to_csv(RES / "neighbour_son.tsv", sep="\t", index=False, float_format="%.6g")
    print(S.to_string(), flush=True)


if __name__ == "__main__":
    main()
