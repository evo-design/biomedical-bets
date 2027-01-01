"""Collect the values shown on the page into numbers.json, rounded as displayed. Reads results/ only."""
import json

import pandas as pd

from common import HERE, HQ_INTACT, HQ_N50, N_PERM, RES

S = json.load(open(RES / "toga_summary.json"))
C = pd.read_csv(RES / "classes.tsv", sep="\t").set_index("group")
F = pd.read_csv(RES / "rodent_families.tsv", sep="\t")
L = pd.read_csv(RES / "colossage.tsv", sep="\t")
Q = pd.read_csv(RES / "refseq_check.tsv", sep="\t")
N = {}
for k in ["n_tables", "n_tables_no_overview", "n_assemblies_overview", "n_species_labels", "n_genes", "n_comparators",
          "hhla2_rank", "hhla2_lost_in_tmigd2_lost", "hhla2_called_in_tmigd2_lost", "hhla2_lost_in_tmigd2_intact",
          "hhla2_called_in_tmigd2_intact", "n_lineages", "n_lineages_strict", "n_single_gene", "n_single_families",
          "n_multi_assembly_species", "n_flip_species", "rodent_families", "rodent_families_with_II",
          "rodent_families_with_LL"]:
    N[k] = int(S[k])
N["hhla2_diff"] = round(S["hhla2_diff"], 2)
N["next_diff"] = round(S["next_diff"], 2)
N["hhla2_pct_lost_tm_lost"] = round(100 * S["hhla2_lost_in_tmigd2_lost"] / S["hhla2_called_in_tmigd2_lost"])
N["hhla2_pct_lost_tm_intact"] = round(100 * S["hhla2_lost_in_tmigd2_intact"] / S["hhla2_called_in_tmigd2_intact"], 1)
for g, r in C.iterrows():
    for k in ["n", "both_I", "only_TMIGD2_I", "only_HHLA2_I", "both_L"]:
        N[f"{g}_{k}"] = int(r[k])
    N[f"{g}_discordant"] = int(r.only_TMIGD2_I + r.only_HHLA2_I)
    N[f"{g}_concordant"] = int(r.both_I + r.both_L)
N["all_concordant_pct"] = round(100 * N["all_concordant"] / N["all_n"])
N["Rodentia_both_I_pct"] = round(100 * N["Rodentia_both_I"] / N["Rodentia_n"])
p = S["permutation"]
N["perm_families"], N["perm_species"], N["perm_both_vary"] = p["n_families"], p["n_species"], p["families_both_vary"]
N["perm_observed"], N["perm_null_mean"] = p["observed"], round(p["null_mean"], 1)
N["perm_p"] = round(p["p_one_sided"], 4)
pg = S["permutation_genus"]
N["perm_genus_units"], N["perm_genus_genera"], N["perm_genus_observed"] = pg["n_units"], pg["n_genera"], pg["observed"]
N["perm_genus_null_mean"], N["perm_genus_p"] = round(pg["null_mean"], 1), round(pg["p_one_sided"], 4)
N["n_perm"] = N_PERM
m = L[L.rule == "main"]
N["lineage_max_species"] = int(m.n_species.max())
N["lineage_singletons"] = int((m.n_species == 1).sum())
for t in ["Yangochiroptera", "Feliformia", "Murinae", "Rhinolophoidea", "Sciuridae", "Lagomorpha", "Canidae",
          "Heteromyidae", "Hyracoidea"]:
    N[f"lineage_{t}"] = int(m[m.taxon == t].n_species.iloc[0])
N["lineage_bat_groups"] = int((m.order == "Chiroptera").sum())
# Lower end of the count of independent double losses: single-species groups are treated as uncertain when the
# species' preferred assembly is not high quality (fewer than HQ_INTACT intact genes or contig N50 below HQ_N50, the
# Fig. 1B bar) or when another species of its genus in the data keeps HHLA2 intact.
Pref = pd.read_csv(RES / "toga_preferred.tsv", sep="\t")
uncertain = []
for sp in m[m.n_species == 1].species:
    r = Pref[Pref.species == sp].iloc[0]
    low_q = (r.n_I < HQ_INTACT) or not (r.contigN50 >= HQ_N50)
    congener_keeps = bool(((Pref.genus == r.genus) & (Pref.species != sp) & (Pref.HHLA2 == "I")).any())
    if low_q or congener_keeps:
        uncertain.append(sp)
N["n_lineages_uncertain_singletons"] = len(uncertain)
N["n_lineages_low"] = int(len(m) - len(uncertain))
N["lineage_rodent_groups"] = int((m.order == "Rodentia").sum())
cri = F[F.family == "Cricetidae"].iloc[0]
mur = F[F.family == "Muridae"].iloc[0]
N["cricetidae_n"], N["cricetidae_II"] = int(cri.n), int(cri.II)
N["muridae_n"], N["muridae_II"], N["muridae_LL"] = int(mur.n), int(mur.II), int(mur.LL)
N["sciuridae_LL"] = int(F[F.family == "Sciuridae"].LL.iloc[0])
P = pd.read_csv(RES / "toga_preferred.tsv", sep="\t")
J = P[P.HHLA2.isin(["I", "L"]) & P.TMIGD2.isin(["I", "L"])]
# Muridae, one of the 3 families in which both genes vary: joint states follow the subfamily (gerbils against the rest)
mur = J[J.family == "Muridae"]
gerb = mur.lineage.str.contains("Gerbillinae")
mst = mur.HHLA2 + mur.TMIGD2
N["muridae_gerbils_II"], N["muridae_gerbils"] = int((mst[gerb] == "II").sum()), int(gerb.sum())
N["muridae_other_LL"], N["muridae_other"] = int((mst[~gerb] == "LL").sum()), int((~gerb).sum())
mars = J[J.clade == "Metatheria"]
N["marsupials_n"] = int(len(mars))
N["marsupials_only_tmigd2_lost"] = int((mars.joint == "I/L").sum())
# Species left out of the joint classes (no definite call at one gene or both). UL, uncertain loss, means inactivating
# mutations without enough evidence for a clear loss; counting UL as lost shows how far the classes depend on the rule.
defin = P.HHLA2.isin(["I", "L"]) & P.TMIGD2.isin(["I", "L"])
anyul = (P.HHLA2 == "UL") | (P.TMIGD2 == "UL")
N["n_species_not_joint"] = int((~defin).sum())
rod = P.lineage.str.contains("Rodentia")
N["rodents_all"] = int(rod.sum())
N["rodents_not_joint"] = int((rod & ~defin).sum())
N["rodents_not_joint_ul"] = int((rod & ~defin & anyul).sum())
U = P.replace({"HHLA2": {"UL": "L"}, "TMIGD2": {"UL": "L"}})
U = U[U.HHLA2.isin(["I", "L"]) & U.TMIGD2.isin(["I", "L"])]
ust = U.HHLA2 + U.TMIGD2
N["ul_as_lost_n"] = int(len(U))
N["ul_as_lost_concordant"] = int(ust.isin(["II", "LL"]).sum())
N["ul_as_lost_concordant_pct"] = round(100 * N["ul_as_lost_concordant"] / N["ul_as_lost_n"])
N["ul_as_lost_only_tmigd2_lost"] = int((ust == "IL").sum())
N["ul_as_lost_only_hhla2_lost"] = int((ust == "LI").sum())
hqall = (P.n_I >= HQ_INTACT) & (P.contigN50 >= HQ_N50)
N["hq_species_all"] = int(hqall.sum())
N["hq_intact_with_ul"] = int((hqall & (((P.HHLA2 == "I") & (P.TMIGD2 == "UL")) |
                                       ((P.HHLA2 == "UL") & (P.TMIGD2 == "I")))).sum())
cet = P[P.lineage.str.contains("Cetacea")]
N["cetaceans_n"], N["cetaceans_tmigd2_ul"] = int(len(cet)), int((cet.TMIGD2 == "UL").sum())
# RefSeq second resource
keep_both = Q[(Q.toga == "I")].groupby("species").gene.count()
keep_both = keep_both[keep_both == 2].index
kb = Q[Q.species.isin(keep_both)]
N["refseq_toga_II_species"] = int(len(keep_both))
N["refseq_toga_II_both_models"] = int(kb.groupby("species").n_models.min().gt(0).sum())
N["refseq_toga_II_lowq"] = int(kb.low_quality.sum())
h = Q[Q.species == "Homo sapiens"].set_index("gene")
N["human_hhla2_aa"], N["human_tmigd2_aa"] = int(h.loc["HHLA2", "longest_aa"]), int(h.loc["TMIGD2", "longest_aa"])
N["refseq_ii_hhla2_min_aa"] = int(kb[kb.gene == "HHLA2"].longest_aa.min())
N["refseq_ii_hhla2_max_aa"] = int(kb[kb.gene == "HHLA2"].longest_aa.max())
N["refseq_ii_tmigd2_min_aa"] = int(kb[kb.gene == "TMIGD2"].longest_aa.min())
N["refseq_ii_tmigd2_max_aa"] = int(kb[kb.gene == "TMIGD2"].longest_aa.max())
lost = Q[(Q.gene == "HHLA2") & Q.toga.isin(["L", "UL"])]
N["refseq_hhla2_lost_species"] = int(len(lost))
N["refseq_hhla2_lost_with_model"] = int((lost.n_models > 0).sum())
N["refseq_hhla2_lost_lowq"] = int(lost.low_quality.sum())
N["refseq_hhla2_lost_min_aa"] = int(lost[lost.n_models > 0].longest_aa.min())
N["refseq_hhla2_lost_max_aa"] = int(lost[lost.n_models > 0].longest_aa.max())
N["rat_hhla2_aa"] = int(Q[(Q.species == "Rattus norvegicus") & (Q.gene == "HHLA2")].longest_aa.iloc[0])
N["rat_tmigd2_aa"] = int(Q[(Q.species == "Rattus norvegicus") & (Q.gene == "TMIGD2")].longest_aa.iloc[0])
N["mouse_models"] = int(Q[Q.species == "Mus musculus"].n_models.sum())
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=0, sort_keys=True))
