"""Collect every number shown on the page into numbers.json (rounded and derived values computed here)."""
import json

import numpy as np
import pandas as pd

from common import HERE, RES


def r(x, d=6):
    # six decimals, so that the page can round each value once (a four-decimal value such as 0.1735 would round
    # again to 0.174 although the exact value, 0.17345, is 0.173 to three decimals)
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else round(float(x), d)


A = pd.read_csv(RES / "assemblies.tsv", sep="\t")
S = pd.read_csv(RES / "L_share_by_bin.tsv", sep="\t", index_col=0)
P = pd.read_csv(RES / "pairs.tsv", sep="\t")
B = pd.read_csv(RES / "pair_bins.tsv", sep="\t").set_index("selection")
R = pd.read_csv(RES / "robustness.tsv", sep="\t").set_index("selection")
K = pd.read_csv(RES / "known_losses.tsv", sep="\t")
N = pd.read_csv(RES / "newer_summary.tsv", sep="\t").set_index("target")
F = pd.read_csv(RES / "refseq_check.tsv", sep="\t")

out = {}
out["toga"] = dict(n_assemblies=len(A), n_genes=int(A.total.max()), total_L=int(A.L.sum()),
                   n_species_dirs=int(A.species_dir.nunique()))
out["bins"] = {b: dict(n_assemblies=int(S.at[b, "n_assemblies"]), L=int(S.at[b, "L"]), share=r(S.at[b, "share"]),
                       share_pct=r(100 * S.at[b, "share"], 1), median_L_inflation=r(S.at[b, "median_L_inflation"], 3))
               for b in S.index}
out["pairs"] = dict(n_pairs=len(P), n_species=int(P.species.nunique()),
                    n_pairs_plotted=int(P.dropna(subset=["excess", "test_n50"]).shape[0]),
                    n_same_assembly=int(P.same_assembly.sum()),
                    n_same_assembly_floor=int((P.same_assembly & (P.ratio < 2) & ~P.haplotype_pair).sum()))


def sel(name, tab=B):
    x = tab.loc[name]
    return dict(n_pairs=int(x.n_pairs), n_species=int(x.n_species), median_f=r(x.median_f), median_r=r(x.median_r),
                median_excess=r(x.median_excess), ci_lo=r(x.ci_lo), ci_hi=r(x.ci_hi), pooled_f=r(x.pooled_f),
                pooled_r=r(x.pooled_r), pooled_excess=r(x.pooled_excess), n_species_ge_020=int(x.n_species_ge_020))


out["headline"] = sel("ratio>=10 & test <50kb")
out["bin_50_500kb"] = sel("ratio>=10 & test 50-500kb")
out["bin_ge_5Mb"] = sel("ratio>=10 & test >=5Mb")
out["any_bin_ratio10"] = sel("ratio>=10 & any test N50")
out["floor_nonhap"] = sel("ratio<2 & not haplotype pair")
out["floor_all"] = sel("ratio<2 & all")
out["ratio_2_10_lt50kb"] = sel("2<=ratio<10 & test <50kb")
F10 = P[(P.ratio >= 10) & (P.test_bin == "<50kb")]
G5 = P[(P.ratio >= 10) & (P.test_bin == ">=5Mb")]
out["bin_ge_5Mb"]["n_with_t2t_comparison"] = int(G5.best_no_n50.sum())
out["headline"]["test_n50_min_kb"] = r(F10.test_n50.min() / 1e3, 1)
out["headline"]["test_n50_max_kb"] = r(F10.test_n50.max() / 1e3, 1)
out["headline"]["n_test_L"] = int(F10.test_L.sum())
out["headline"]["n_fwd"] = int(F10.fwd_n.sum())
spx = F10.groupby("species").excess.mean()
out["headline"]["species_min_excess"] = r(spx.min())
out["headline"]["species_max_excess"] = r(spx.max())
out["headline"]["n_species_negative"] = int((spx < 0).sum())
out["headline"]["mandrill_excess"] = r(spx["Mandrillus_sphinx"])
out["headline"]["negative_species"] = {sp: r(v) for sp, v in spx[spx < 0].items()}
out["headline"]["primate_reverse"] = {sp: r(F10[F10.species == sp].r.mean(), 2) for sp in
                                      ["Cebus_albifrons", "Erythrocebus_patas", "Mandrillus_sphinx"]}
out["robustness"] = dict(
    intact_I_or_PI=r(R.at["intact = I or PI", "median_excess"]),
    core_genes=r(R.at["genes called I, PI, L, or UL in both", "median_excess"]),
    no_t2t=sel("comparison assembly has an N50 (no T2T partner)", R),
    loso_min=r(R.loso_min.iloc[0]), loso_max=r(R.loso_max.iloc[0]))
inst = K.groupby(["species", "gene"]).cls.apply(lambda x: not x.isin(["I", "PI"]).any())
out["known_losses"] = dict(n_instances=len(inst), n_never_intact=int(inst.sum()), n_species=int(K.species.nunique()),
                           failures=[f"{s} {g}" for (s, g), ok in inst.items() if not ok])

nw = {}
for t, x in N.iterrows():
    nw[t] = dict(label=x.label, n_loss_genes=int(x.n_loss_genes), n_loss_intact=int(x.n_loss_intact),
                 loss_intact_frac=r(x.loss_intact_frac), control_intact=r(x.control_intact),
                 control_intact_floor=r(x.control_intact_floor), identity_floor=r(x.identity_floor),
                 excess_first_rule=r(x.excess_first_rule), excess_consistent=r(x.excess_consistent),
                 old_max_contig_n50_kb=r(x.old_max_contig_n50 / 1e3, 1), old_min_contig_n50_kb=r(x.old_min_contig_n50 / 1e3, 1),
                 positive_controls=x.positive_controls)
out["newer"] = nw
ex1, ex2 = N.excess_first_rule, N.excess_consistent
out["newer_summary"] = dict(
    n_targets=len(N), n_species=int(N.label.str.replace(r" \(\d+\)", "", regex=True).nunique()),
    n_positive_first=int((ex1 > 0).sum()), n_positive_consistent=int((ex2 > 0).sum()),
    first_min_pos=r(ex1[ex1 > 0].min()), first_max=r(ex1.max()), consistent_min_pos=r(ex2[ex2 > 0].min()),
    consistent_max=r(ex2.max()), narwhal_first=r(ex1["narwhal"]), narwhal_consistent=r(ex2["narwhal"]),
    control_intact_min=r(N.control_intact.min()), control_intact_max=r(N.control_intact.max()),
    lt50_targets=sorted(N.index[N.old_max_contig_n50 < 5e4]),
    lt50_consistent_median=r(ex2[N.old_max_contig_n50 < 5e4].median()))
# positive controls: UCP1, KLK8, and MMP12 are reported lost in cetaceans, so they should be broken in the three
# cetacean targets
cet = N.index.isin(["finwhale", "humpback", "narwhal"])
pcc = N[cet].positive_controls.str.split(";").explode()
out["newer_summary"]["cetacean_controls_broken"] = int((pcc.str.split(":").str[1] != "intact").sum())
out["newer_summary"]["cetacean_controls_total"] = len(pcc)

rs = {}
for x in F.itertuples(index=False):
    rs.setdefault(x.old, {})[x.toga_class] = dict(n_calls=int(x.n_calls), n_intact=int(x.n_intact),
                                                  intact_frac=r(x.intact_frac_all), label=x.label)
out["refseq"] = rs
olds = ["HLcamBac1", "HLcasCan3", "HLeleMax1"]
out["refseq_summary"] = dict(
    control_I_min=r(min(rs[o]["I"]["intact_frac"] for o in olds)), control_I_max=r(max(rs[o]["I"]["intact_frac"] for o in olds)),
    old_n50_min_kb=r(A.set_index("assembly").loc[olds, "n50"].min() / 1e3, 1),
    old_n50_max_kb=r(A.set_index("assembly").loc[olds, "n50"].max() / 1e3, 1),
    miniprot_consistent={o: r(N.loc[t, "excess_consistent"]) for o, t in
                         zip(olds, ["bactriancamel", "beaver", "asianelephant"])},
    miniprot_first={o: r(N.loc[t, "excess_first_rule"]) for o, t in zip(olds, ["bactriancamel", "beaver", "asianelephant"])})

with open(HERE / "numbers.json", "w") as fh:
    json.dump(out, fh, indent=1, sort_keys=True)
    fh.write("\n")
print(json.dumps(out["headline"], indent=1))
