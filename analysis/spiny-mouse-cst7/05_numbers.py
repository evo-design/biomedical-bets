"""Collect every number shown on the spiny-mouse-cst7 page into numbers.json (reads results/)."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
n = {}

# TOGA
t = pd.read_csv(RES / "toga_cst7.tsv", sep="\t", keep_default_na=False)
t["species"] = t.species.str.split().str[:2].str.join(" ")  # merge subspecies rows to the binomial
aco, oth = t[t.acomys == 1], t[t.acomys == 0]
n["toga_muroidea_assemblies"] = len(t)
n["toga_acomys_assemblies"] = len(aco)
n["toga_acomys_species"] = aco.species.nunique()
n["toga_acomys_two_intact"] = int((aco.cst7_intact_loci == 2).sum())
n["toga_other_assemblies"] = len(oth)
n["toga_other_species"] = oth.species.nunique()
n["toga_other_loci"] = oth.cst7_loci.value_counts().to_dict()
n["toga_other_intact_loci"] = oth.cst7_intact_loci.value_counts().to_dict()
n["toga_other_two_or_more_intact"] = int((oth.cst7_intact_loci >= 2).sum())
n["toga_other_max_loci"] = int(oth.cst7_loci.max())
n["toga_other_status"] = oth.cst7_status.value_counts().to_dict()
d = pd.read_csv(RES / "toga_acomys_only_duplications.tsv", sep="\t")
n["toga_acomys_only_duplications"] = len(d)
n["toga_acomys_only_duplication_genes"] = list(d.gene)
n["toga_acomys_only_duplication_symbols"] = list(d.symbol)
summ = dict(l.rstrip("\n").split("\t") for l in open(RES / "toga_summary.tsv"))
n["toga_genes_with_orthology_calls"] = int(summ["genes_with_orthology_calls"])

# raw genomes
g = pd.read_csv(RES / "cst7_by_genome.tsv", sep="\t", keep_default_na=False)
c = pd.read_csv(RES / "cst7_copies.tsv", sep="\t", keep_default_na=False)
g["species"] = g.species.str.split().str[:2].str.join(" ")
ga, gc = g[g.group == "spiny mouse"], g[g.group != "spiny mouse"]
n["raw_assemblies"] = len(g)
n["raw_acomys_assemblies"] = len(ga)
n["raw_acomys_species"] = ga.species.nunique()
two = ga[ga.cst7_intact == 2]
n["raw_acomys_two_intact"] = len(two)
n["raw_acomys_two_intact_species"] = two.species.nunique()
n["raw_acomys_two_intact_assemblies"] = list(two.genome)
n["raw_acomys_one_intact_assemblies"] = list(ga[ga.cst7_intact == 1].genome)
both = ga[(ga.intact_ancestral == 1) & (ga.intact_new == 1)]
n["raw_acomys_both_sites"] = len(both)
n["raw_acomys_both_sites_species"] = both.species.nunique()
n["raw_controls"] = len(gc)
n["raw_controls_one_intact"] = int((gc.cst7_intact == 1).sum())
n["raw_controls_one_intact_ancestral"] = int(((gc.cst7_intact == 1) & (gc.intact_ancestral == 1)).sum())
n["raw_controls_no_intact"] = list(gc[gc.cst7_intact == 0].genome)
n["raw_controls_max_intact"] = int(gc.cst7_intact.max())
ca = c[(c.group == "spiny mouse") & (c.intact == 1)]
n["raw_acomys_copy_identity_to_mouse_min_pct"] = round(100 * ca.identity.min(), 1)
n["raw_acomys_copy_identity_to_mouse_max_pct"] = round(100 * ca.identity.max(), 1)
cc = c[(c.group != "spiny mouse") & (c.intact == 1) & (c.genome != "Mus_musculus")]
n["raw_control_copy_identity_to_mouse_min_pct"] = round(100 * cc.identity.min(), 1)
n["raw_control_copy_identity_to_mouse_max_pct"] = round(100 * cc.identity.max(), 1)


def kb_list(df):
    return {x.genome: float(x.acss1_mapre1_kb) for x in df.itertuples() if x.acss1_mapre1_kb != ""}


jn = kb_list(ga)
n["junction_kb_acomys"] = jn
clean = {k: v for k, v in jn.items() if int(ga.set_index("genome").loc[k, "acss1_mapre1_gap_bases"] or 0) == 0}
n["junction_kb_acomys_gapfree_min"] = min(clean.values())
n["junction_kb_acomys_gapfree_max"] = max(clean.values())
n["junction_kb_acomys_gapfree_n"] = len(clean)
n["junction_gap_bases"] = {x.genome: int(x.acss1_mapre1_gap_bases) for x in g.itertuples()
                           if x.acss1_mapre1_gap_bases not in ("", 0, "0")}
jc = kb_list(gc)
n["junction_kb_controls"] = jc
n["junction_mb_controls_min"] = round(min(jc.values()) / 1000, 1)
n["junction_mb_controls_max"] = round(max(jc.values()) / 1000, 1)
n["junction_mb_mouse"] = round(jc["Mus_musculus"] / 1000, 1)
n["junction_n_controls"] = len(jc)
n["copies"] = {f"{x.genome}:{x.copy}": {"site": x.site, "intact": int(x.intact), "coverage": x.coverage,
                                         "identity": x.identity, "neighbors": x.neighbors, "contig": x.contig,
                                         "start": int(x.start)} for x in c.itertuples()}
import re  # noqa: E402
apm = [int(re.search(r"Apmap:(\d+)kb", x.neighbors).group(1)) for x in ca.itertuples() if x.site == "ancestral"]
n["acomys_ancestral_copy_to_apmap_kb_min"], n["acomys_ancestral_copy_to_apmap_kb_max"] = min(apm), max(apm)
newc = ca[ca.site == "new"]
n["acomys_new_site_copies"] = len(newc)
n["acomys_new_copy_to_acss1_kb"] = sorted(int(re.search(r"Acss1:(\d+)kb", x).group(1)) for x in newc.neighbors)
n["acomys_new_copy_to_mapre1_kb"] = sorted(int(re.search(r"Mapre1:(\d+)kb", x).group(1)) for x in newc.neighbors)
n["kempi_second_copy_neighbors"] = c[(c.genome == "Aco_kempi") & (c.site == "unplaced")].neighbors.tolist()
n["kempi_second_copy_to_vsx1_kb"] = int(re.search(r"Vsx1:(\d+)kb", n["kempi_second_copy_neighbors"][0]).group(1))
# A. russatus: the interval between the two blocks of Fig. 1A (Mapre1 at one end of the chromosome, Syndig1 near the
# other), from the miniprot flank alignments
fl = pd.read_csv(RES / "miniprot_best_flanks.tsv", sep="\t").set_index(["genome", "query"])
m1, s1 = fl.loc[("Aco_russatus", "Mapre1")], fl.loc[("Aco_russatus", "Syndig1")]
assert m1.contig == s1.contig and m1.end < s1.start, "A. russatus Mapre1 and Syndig1 not in the expected order"
n["russatus_mapre1_to_syndig1_mb"] = round((s1.start - m1.end) / 1e6, 2)
n["percivali_junction_kb"] = jn.get("Aco_percivali")
n["percivali_junction_gap_bases"] = n["junction_gap_bases"].get("Aco_percivali")

# RefSeq
r = pd.read_csv(RES / "refseq_cst7.tsv", sep="\t", keep_default_na=False)
p = pd.read_csv(RES / "refseq_pairs.tsv", sep="\t")
n["refseq_genes"] = {x.gene: {"species": x.species, "description": x.description, "protein": x.protein,
                              "length_aa": int(x.length_aa), "coding_exons": int(x.coding_exons),
                              "rnaseq_samples": int(x.rnaseq_samples), "start": int(x.start), "end": int(x.end)}
                     for x in r.itertuples()}
for x in p.itertuples():
    k = x.species.split("_")[1]
    n[f"refseq_{k}_identical"] = int(x.identical)
    n[f"refseq_{k}_aligned"] = int(x.aligned)
    n[f"refseq_{k}_identity_pct"] = float(x.identity_pct)
    n[f"refseq_{k}_distance_bp"] = int(x.distance_bp)
    n[f"refseq_{k}_distance_mb"] = round(x.distance_bp / 1e6, 2)
    n[f"refseq_{k}_lengths"] = [int(x.length_1), int(x.length_2)]

json.dump(n, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps({k: v for k, v in n.items() if k != "copies"}, indent=1))
