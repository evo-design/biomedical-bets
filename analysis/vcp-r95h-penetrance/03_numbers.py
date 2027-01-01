"""Collect every number the page cites into numbers.json, from results/ written by steps 01 and 02."""
import csv
import json
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def rows(name):
    return list(csv.DictReader(open(RES / name), delimiter="\t"))


O = rows("orthologs_res95.tsv")
fer = [r for r in O if r["group"] == "Fereuungulata"]
oth = [r for r in O if r["group"] == "other mammals"]
non = [r for r in O if r["group"] == "non-mammals"]
full = lambda r: r["n_aligned"] == "806" and r["length"] == "806"  # noqa: E731
only95 = [r for r in fer if r["n_diff"] == "1" and r["diffs"] == "R95H"]
# fixed facts of the analysis: the residue studied, the window shown in figure 1, and the human protein length
human = next(r for r in O if r["species"] == "Homo sapiens")
out = {"setup": {"residue": 95, "window_start": 85, "window_end": 105, "human_length": int(human["length"]),
                 "figure_species": 14},
       "orthologs": {
    "n_genes": len(O),
    "n_mammal_species": len(fer) + len(oth),
    "fer_n": len(fer),
    "fer_his": sum(r["res95"] == "H" for r in fer),
    "fer_by_order": dict(Counter(r["order"] for r in fer).most_common()),
    "fer_cetaceans": sum(r["cetacean"] == "True" for r in fer),
    "other_mammals_n": len(oth),
    "other_mammals_arg": sum(r["res95"] == "R" for r in oth),
    "other_mammals_by_subgroup": dict(Counter(r["subgroup"] for r in oth).most_common()),
    "other_mammals_identical_to_human": sum(r["n_diff"] == "0" and full(r) for r in oth),
    "other_mammals_identical_length_differs": sum(r["n_diff"] == "0" and not full(r) for r in oth),
    "non_mammals_n": len(non),
    "non_mammals_residues": dict(Counter(r["res95"] for r in non).most_common()),
    "non_mammal_his_species": [r["species"] for r in non if r["res95"] == "H"],
    "non_mammal_cys_species": [r["species"] for r in non if r["res95"] == "C"],
    "fer_only_r95h_full_length": sum(full(r) for r in only95),
    "fer_only_r95h_with_gaps": sum(not full(r) for r in only95),
    "fer_only_r95h_with_gaps_orders": sorted({r["order"] for r in only95 if not full(r)}),
    "fer_r95h_plus_one": sum(r["n_diff"] == "2" for r in fer),
    "fer_max_diff": max(int(r["n_diff"]) for r in fer),
    "fer_only_r95h_examples": {r["common_name"]: r["species"] for r in only95 if full(r) and r["common_name"] in (
        "dog", "domestic cat", "giant panda", "polar bear", "Arabian camel", "alpaca", "goat", "sheep", "red deer",
        "Weddell seal", "Malayan pangolin", "Chinese pangolin")},
}}

U = rows("uniprot_res95.tsv")
out["uniprot"] = {
    "records": len(U),
    "fer_records": sum(r["fereuungulata"] == "True" for r in U),
    "fer_his": sum(r["fereuungulata"] == "True" and r["res95"] == "H" for r in U),
    "fer_gap": sum(r["fereuungulata"] == "True" and r["res95"] == "-" for r in U),
    "other_records": sum(r["fereuungulata"] == "False" for r in U),
    "other_arg": sum(r["fereuungulata"] == "False" and r["res95"] == "R" for r in U),
    "other_his": sum(r["fereuungulata"] == "False" and r["res95"] == "H" for r in U),
    "other_residues": dict(Counter(r["res95"] for r in U if r["fereuungulata"] == "False").most_common()),
}

G = rows("gnomad_r95h.tsv")
gd = {(r["dataset"], r["population"]): r for r in G}
ages = rows("gnomad_r95h_ages.tsv")
with_age = [(r["bin"], int(r["carriers"])) for r in ages if int(r["carriers"])]
out["gnomad"] = {
    "exome_ac": int(gd[("exome", "all")]["ac"]), "exome_an": int(gd[("exome", "all")]["an"]),
    "exome_hom": int(gd[("exome", "all")]["homozygotes"]),
    "exome_fin_ac": int(gd[("exome", "fin")]["ac"]), "exome_fin_an": int(gd[("exome", "fin")]["an"]),
    "exome_nfe_ac": int(gd[("exome", "nfe")]["ac"]), "exome_nfe_an": int(gd[("exome", "nfe")]["an"]),
    "genome_ac": int(gd[("genome", "all")]["ac"]), "genome_an": int(gd[("genome", "all")]["an"]),
    "exome_af": int(gd[("exome", "all")]["ac"]) / int(gd[("exome", "all")]["an"]),
    "exome_fin_af": int(gd[("exome", "fin")]["ac"]) / int(gd[("exome", "fin")]["an"]),
    "exome_nfe_af": int(gd[("exome", "nfe")]["ac"]) / int(gd[("exome", "nfe")]["an"]),
    "carriers_with_age": sum(c for _, c in with_age),
    "age_min": int(with_age[0][0].split("-")[0]), "age_max": int(with_age[-1][0].split("-")[1]),
    "age_bins": dict(with_age),
}
P = rows("clinvar_plp_missense_gnomad.tsv")
ac = {r["hgvsp"]: int(r["exome_ac"]) for r in P}
af = {r["hgvsp"]: int(r["exome_ac"]) / int(r["exome_an"]) for r in P if int(r["exome_ac"]) > 0}   # AN varies by site
out["clinvar"] = {
    "plp_missense": len(P),
    "plp_missense_in_gnomad": sum(int(r["exome_ac"]) > 0 for r in P),
    "r95h_rank": 1 + sum(int(r["exome_ac"]) > ac["p.Arg95His"] for r in P),
    "second_highest": P[1]["hgvsp"], "second_highest_ac": int(P[1]["exome_ac"]),
    "r93c_ac": ac["p.Arg93Cys"], "r155h_ac": ac["p.Arg155His"],
    "r95h_af_rank": 1 + sum(v > af["p.Arg95His"] for v in af.values()),
    "r95h_af_per_million": 1e6 * af["p.Arg95His"], "r93c_af_per_million": 1e6 * af["p.Arg93Cys"],
    "r93c_an": next(int(r["exome_an"]) for r in P if r["hgvsp"] == "p.Arg93Cys"),
    "r155h_af_per_million": 1e6 * af["p.Arg155His"],
    "exome_an_range_present": [min(int(r["exome_an"]) for r in P if int(r["exome_ac"]) > 0),
                               max(int(r["exome_an"]) for r in P if int(r["exome_ac"]) > 0)],
    "r95g_classification": next(r["clinical_significance"] for r in P if r["hgvsp"] == "p.Arg95Gly"),
}
C = {r["field"]: r["value"] for r in rows("clinvar_r95h.tsv")}
out["clinvar"]["r95h"] = C

with open(HERE / "numbers.json", "w") as fo:
    json.dump(out, fo, indent=1)
    fo.write("\n")
print(json.dumps(out, indent=1))
