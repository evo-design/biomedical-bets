"""Collect every value quoted on the page into numbers.json. Reads only results/."""
import json
import numpy as np, pandas as pd
from common import HERE, RES

ct = pd.read_csv(RES / "copies_table.tsv", sep="\t").set_index("set")
tt = pd.read_csv(RES / "copies_tests.tsv", sep="\t").set_index("test")
vt = pd.read_csv(RES / "versions_table.tsv", sep="\t")
vs = pd.read_csv(RES / "versions_tests.tsv", sep="\t").set_index("test")
rg = pd.read_csv(RES / "regime_exons.tsv", sep="\t")
ex = pd.read_csv(RES / "example_bases.tsv", sep="\t")
ac = pd.read_csv(RES / "alignment_classes.tsv", sep="\t")
asites = pd.read_csv(RES / "alignment_sites.tsv.gz", sep="\t")
acp = pd.read_csv(RES / "alignment_copies.tsv", sep="\t")
cv = pd.read_csv(RES / "clinvar_table.tsv", sep="\t")
sh = pd.read_csv(RES / "scatter_hist.tsv", sep="\t")


def F(x, d=4):
    return None if pd.isna(x) else round(float(x), d)


def V(s, t):
    return vt[(vt.set == s) & (vt.track == t)].iloc[0]


N = {}
N["exons"] = {"scored": int(sh.n.sum()), "regime": int(ct.loc["regime", "n"]), "regime_genes": int(ct.loc["regime", "genes"]),
              "regime_share_of_scored": F(ct.loc["regime", "n"] / sh.n.sum(), 6), "matched": int(ct.loc["matched", "n"]),
              "matched_per_regime": 10, "regime_mam2023_median": F(V("regime", "mam2023")["median"], 3),
              "matched_mam2023_median": F(V("matched", "mam2023")["median"], 3)}
cp = {}
for s in ["regime", "matched", "fast_controls", "named_controls"]:
    r = ct.loc[s]
    # shares kept at 6 decimals so that percentages shown to one decimal are not rounded twice
    cp[s] = {"n": int(r.n), "n_dup": int(r.n_dup), "dup": F(r.dup, 6), "n_single": int(r.n_single),
             "single": F(r.single, 6), "n_inter": int(r.n_inter), "inter": F(r.inter, 6),
             "pseudo_parent": F(r.pseudo_parent, 6)}
cp["or_dup_exon"] = F(tt.loc["duplicated_exon_level", "odds_ratio"], 2)
cp["p_dup_exon"] = float(f"{tt.loc['duplicated_exon_level', 'p']:.1e}")
cp["or_dup_gene"] = F(tt.loc["duplicated_gene_level", "odds_ratio"], 2)
cp["or_pseudo_parent"] = F(tt.loc["pseudogene_parent_exon_level", "odds_ratio"], 2)
cp["p_dup_gene"] = float(f"{tt.loc['duplicated_gene_level', 'p']:.1e}")
cp["or_pseudo_parent_gene"] = F(tt.loc["pseudogene_parent_gene_level", "odds_ratio"], 2)
cp["p_pseudo_parent_gene"] = float(f"{tt.loc['pseudogene_parent_gene_level', 'p']:.1e}")
cp["regime_genes_pseudo_parent"] = int(tt.loc["pseudogene_parent_gene_level", "a"])
cp["matched_genes_pseudo_parent"] = int(tt.loc["pseudogene_parent_gene_level", "c"])
cp["matched_genes"] = int(tt.loc["pseudogene_parent_gene_level", "c"] + tt.loc["pseudogene_parent_gene_level", "d"])
N["copies"] = cp
tr = {}
for t in ["prim2023", "prim2026", "primLRT2023", "p30"]:
    d = {}
    for s in ["regime", "regime_dup", "regime_single", "regime_inter", "matched", "fast_controls", "named_controls"]:
        r = V(s, t)
        d[s] = {"n_scored": int(r.n_scored), "median": F(r["median"], 3), "n_le015": int(r.n_le015), "frac_le015": F(r.frac_le015),
                "n_not_le015": int(r.n_scored - r.n_le015), "frac_not_le015": F(1 - r.frac_le015),
                "n_relaxed_q": int(r.n_relaxed_q), "frac_relaxed_q": F(r.frac_relaxed_q),
                "n_not_relaxed_q": int(r.n_scored - r.n_relaxed_q), "frac_not_relaxed_q": F(1 - r.frac_relaxed_q),
                "median_pct": F(r.median_pct, 1)}
    d["threshold_q"] = F(V("regime", t).threshold_q, 3)
    tr[t] = d
tr["q0_share"] = F(vs.loc["q0_share_prim2023_le015_all", "value"])
tr["primLRT2023"]["regime"]["n_missing"] = int(N["exons"]["regime"] - tr["primLRT2023"]["regime"]["n_scored"])
tr["p30_mwu_p_regime_vs_matched"] = float(f"{vs.loc['mannwhitney_p_regime_vs_matched_p30', 'value']:.1g}")
tr["r_prim2023_prim2026"] = F(vs.loc["r_prim2023_prim2026_nonregime", "value"], 3)
tr["r_n"] = int(vs.loc["r_prim2023_prim2026_nonregime", "n"])
still = {"n": int(vs.loc["still_le015_prim2026_n", "value"]),
         "dup": F(vs.loc["still_le015_prim2026_frac_dup", "value"]),
         "n_single": int(round(vs.loc["still_le015_prim2026_frac_single", "value"] *
                               vs.loc["still_le015_prim2026_frac_single", "n"])),
         "relaxed_p30": F(vs.loc["still_le015_prim2026_frac_relaxed_p30", "value"]),
         "all_three_n": int(vs.loc["relaxed_in_prim2026_LRT_p30_n", "value"]),
         "all_three_genes": str(vs.loc["relaxed_in_prim2026_LRT_p30_n", "note"]).split(",")}
tr["still_relaxed_2026"] = still
N["tracks"] = tr
e12 = ex[ex.pos12]
N["example_fbxo38_exon7"] = {"start": int(ex.pos.min()), "end": int(ex.pos.max()),
                             **{t: F(e12[t].mean(), 2) for t in ["prim2023", "prim2026", "primLRT2023", "p30", "mam2023"]},
                             "prim2023_min": F(ex.prim2023.min(), 2)}
# alignment rows
al = {}
for g in ["regime_dup", "regime_single", "matched", "fast_controls"]:
    x = ac[ac.group == g]
    al[g] = {"n": int(len(x)), **{c: int((x.cls == c).sum()) for c in ["A2", "A1", "D", "E", "N"]}}
reg = ac[ac.group.str.startswith("regime")]
al["regime"] = {"n": int(len(reg)), **{c: int((reg.cls == c).sum()) for c in ["A2", "A1", "D", "E", "N"]},
                "A2_share": F((reg.cls == "A2").mean()), "A_share": F(reg.cls.isin(["A1", "A2"]).mean()),
                "sizebug_sites": F(reg.frac_neg_sizebug23.max()), "missing_rows_exons": int(reg.missing_rows.sum())}
neg = asites[asites.prim2023 <= -1]
for g in ["regime_dup", "regime_single"]:
    x = neg[neg.group == g]
    al[g]["median_mismatch23"] = F(x.mismatch23.median(), 1)
    al[g]["median_mismatch25"] = F(x.mismatch25.median(), 1)
    # per-exon medians (as plotted in Fig. 2C), then the median across exons
    pe = x.groupby("exon_id")[["mismatch23", "mismatch25"]].median()
    al[g]["exon_median_mismatch23"] = F(pe.mismatch23.median(), 2)
    al[g]["exon_median_mismatch25"] = F(pe.mismatch25.median(), 2)
    al[g]["n_exons_with_neg"] = int(len(pe))
al["copies"] = {"n_a2": int(len(acp)), "n_found_ge50": int((acp.frac_changed_found_as_copy >= 0.5).sum()),
                "median_found": F(acp.frac_changed_found_as_copy.median(), 3),
                "identity23_median": F(acp.identity23.median(), 3), "identity25_median": F(acp.identity25.median(), 3),
                "n_identity": int(acp.identity23.notna().sum()),
                "n_identity23_lower": int((acp.identity23 < acp.identity25).sum()),
                "median_replaced_genomes": F(acp.n_replaced_genomes.median(), 1),
                "median_identity_genomes": F(acp.n_identity_genomes.median(), 1)}
m = reg.merge(rg[["exon_id", "prim2026_p12"]], on="exon_id")
al["by_class_2026"] = {c: {"n": int((m.cls == c).sum()), "still_le015": int(((m.cls == c) & (m.prim2026_p12 <= 0.15)).sum()),
                           "fixed": int(((m.cls == c) & (m.prim2026_p12 > 0.15)).sum()),
                           "median_prim2026": F(m[m.cls == c].prim2026_p12.median(), 3)} for c in ["A2", "A1", "D"]}
N["alignment_rows"] = al
c = {}
for (g, k), r in cv.set_index(["grp", "cls"]).iterrows():
    c.setdefault(g, {})[k.replace("/", "")] = {"n": int(r.n), "n_exons": int(r.n_exons), "n_neg23": int(r.n_neg23),
                                               "frac_neg23": F(r.frac_neg23), "n_le_m2_23": int(r.n_le_m2_23),
                                               "n_neg26": int(r.n_neg26), "frac_neg26": F(r.frac_neg26),
                                               "n_neg23_not26": int(r.n_neg23_not26)}
N["clinvar"] = c
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
