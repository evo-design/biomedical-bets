"""Step 04b. SON's poison exon under engineered aneuploidy, NMD inhibition and SON knockdown.

Comparisons (recount3 junction counts from step 02; runs summed per biological replicate; quasi-binomial test of the
SON exit-junction share, as in step 04):
  Engineered aneuploidy (SRP115894; isogenic lines from one study):
    RPE1 trisomy 21 vs its parental RPE1 H2B-GFP line          (an extra chromosome 21 in a new genetic background)
    RPE1 trisomy 5 + trisomy 12 vs parental RPE1               (aneuploidy without a chromosome 21 gain)
    HCT116 tetrasomy 5 vs parental HCT116                       (same)
    HCT116 H2B-GFP trisomy 8 vs parental HCT116 H2B-GFP         (same)
  NMD inhibition: HeLa SMG6+SMG7 double knockdown and UPF1 knockdown against their scramble controls (SRP083135);
    H9 embryonic stem cells, UPF1 knockdown (SRP074494).
  SON knockdown: H1 embryonic stem cells, SON shRNA vs control (ERP003259 / E-MTAB-1687; runs pooled per library).
For each comparison the table gives the pooled exit share, the skipping-junction share (productive SON mRNA) and the
NMD-inhibition ceiling (exit + skipping reads) / skipping reads, the most productive mRNA could rise if every
poison-exon transcript were redirected to skipping (a bound for the cells measured).

Output: results/son_controls.tsv
"""
import numpy as np
import pandas as pd

from common import BIG, RES, SON, read_md, two_group_logit

EXIT = f"{SON['chrom']}:{SON['exit'][0]}-{SON['exit'][1]}:{SON['strand']}"
SKIP = f"{SON['chrom']}:{SON['skip'][0]}-{SON['skip'][1]}:{SON['strand']}"


def units(project, test_rails, ref_rails):
    """Per-run NUM/DEN for the SON exit and skip junctions, grouped into replicate units.
    test_rails / ref_rails: dict unit -> list of rail_ids."""
    z = np.load(BIG / "counts" / f"{project}.npz")
    ie, isk = np.where(z["jid"] == EXIT)[0][0], np.where(z["jid"] == SKIP)[0][0]
    rail = pd.Series(np.arange(len(z["rail_id"])), index=z["rail_id"])
    rows = []
    for grp, d in ((1, test_rails), (0, ref_rails)):
        for u, rr in sorted(d.items()):
            missing = set(rr) - set(rail.index)
            if missing:
                raise RuntimeError(f"{project}: runs {sorted(missing)} missing from counts")
            c = rail[list(rr)].to_numpy()
            rows.append(dict(unit=u, g=grp, n=z["NUM"][ie, c].sum(), d=z["DEN"][ie, c].sum(),
                             n_skip=z["NUM"][isk, c].sum(), d_skip=z["DEN"][isk, c].sum()))
    return pd.DataFrame(rows)


def compare(kind, name, project, test_rails, ref_rails):
    U = units(project, test_rails, ref_rails)
    dl, se, p, df = two_group_logit(U.n.to_numpy(), U.d.to_numpy(), U.g.to_numpy())
    T, R = U[U.g == 1], U[U.g == 0]
    out = dict(kind=kind, comparison=name, project=project, n_test=len(T), n_ref=len(R),
               share_ref=R.n.sum() / R.d.sum(), share_test=T.n.sum() / T.d.sum(), exit_reads=int(U.n.sum()),
               dlogit=dl, se=se, p=p, df=int(df), skip_share_ref=R.n_skip.sum() / R.d_skip.sum(),
               skip_share_test=T.n_skip.sum() / T.d_skip.sum())
    # reads leaving the upstream exon go to the poison exon (exit) or skip it; the skipping junction's own denominator
    # also holds the poison-exon-to-downstream reads, so it counts each poison-exon transcript twice and is not used here
    out["ceiling_test"] = (T.n.sum() + T.n_skip.sum()) / T.n_skip.sum()
    return out


def by_title(project, pattern_units):
    md = read_md(project)
    out = {}
    for u, pat in pattern_units.items():
        r = md[md.sample_title.str.fullmatch(pat)].rail_id.tolist()
        if not r:
            raise RuntimeError(f"{project}: no runs match {pat}")
        out[u] = r
    return out


def main():
    rows = []
    P = "SRP115894"
    rep = lambda prefix: {f"{prefix}_{i}": rf"{prefix}_{i}" for i in (1, 2, 3)}  # noqa: E731
    for name, test, ref in [
            ("RPE1 trisomy 21", "RPE1_hTERT_H2B_GFP_21.3", "RPE1_hTERT_H2B_GFP"),
            ("RPE1 trisomy 5 and 12", "RPE1_hTERT_5.3_12.3", "RPE1_hTERT"),
            ("HCT116 tetrasomy 5", "HCT116_5.4", "HCT116"),
            ("HCT116 trisomy 8", "HCT116_H2B_GFP_8.3.c7", "HCT116_H2B_GFP")]:
        rows.append(compare("engineered aneuploidy", name, P, by_title(P, {k: v.replace(".", r"\.")
                                                                           for k, v in rep(test).items()}),
                            by_title(P, rep(ref))))
    P = "SRP083135"
    rows.append(compare("NMD inhibition", "HeLa SMG6+SMG7 knockdown", P,
                        by_title(P, {f"dKD{i}": f"dKD{i}" for i in (1, 2, 3)}),
                        by_title(P, {f"scr{i}": f"scr{i}" for i in (4, 5, 6)})))
    rows.append(compare("NMD inhibition", "HeLa UPF1 knockdown", P,
                        by_title(P, {f"UPF1_KD{i}": f"UPF1_KD{i}" for i in (1, 2, 3)}),
                        by_title(P, {f"scr{i}": f"scr{i}" for i in (1, 2, 3)})))
    P = "SRP074494"
    rows.append(compare("NMD inhibition", "H9 stem cells, UPF1 knockdown", P,
                        by_title(P, {f"siUpf1_{i}": f"Experimental Sample_siUpf1_{i}" for i in (1, 2)}),
                        by_title(P, {f"siLuc_{i}": f"Control Sample_siLuc_{i}" for i in (1, 2)})))
    P = "ERP003259"
    md = read_md(P)[["rail_id", "external_id"]]
    runs = pd.read_csv(BIG / "ena" / "ERP003259_runs.tsv", sep="\t")
    md = md.merge(runs, left_on="external_id", right_on="run_accession", how="inner")
    if len(md) != 12:
        raise RuntimeError(f"ERP003259: expected 12 annotated runs, found {len(md)}")
    kd = {u: g.rail_id.tolist() for u, g in md[md.library_name.str.contains("SONknockdown")].groupby("library_name")}
    ct = {u: g.rail_id.tolist() for u, g in md[md.library_name.str.contains("control")].groupby("library_name")}
    rows.append(compare("SON knockdown", "H1 stem cells, SON knockdown", P, kd, ct))
    S = pd.DataFrame(rows)
    S.to_csv(RES / "son_controls.tsv", sep="\t", index=False, float_format="%.6g")
    pd.set_option("display.width", 250)
    print(S.to_string(), flush=True)


if __name__ == "__main__":
    main()
