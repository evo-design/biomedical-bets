"""Collect every number shown on the page into numbers.json (rounded as displayed)."""
import json
import re
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"

H = pd.read_csv(RES / "human.tsv", sep="\t").set_index("measure").value
O = pd.read_csv(RES / "orthology_calls.tsv", sep="\t")
OC = pd.read_csv(RES / "orthology_context.tsv", sep="\t").set_index("measure").value
SY = pd.read_csv(RES / "synteny_summary.tsv", sep="\t").set_index("measure").value
MS = pd.read_csv(RES / "mouse_screens.tsv", sep="\t")
ML = pd.read_csv(RES / "mouse_lines.tsv", sep="\t").set_index("line")
SS = pd.read_csv(RES / "shared_sites.tsv", sep="\t").set_index("gene")

r1 = lambda x: round(float(x), 1)
r2 = lambda x: round(float(x), 2) + 0.0
pct = lambda x: round(100 * float(x), 1)
N = {}

# ---------------------------------------------------------------- human screens
for g in ("RNF113A", "RNF113B"):
    N[f"depmap_{g}_n_models"] = int(float(H[f"depmap_{g}_n_models"]))
    N[f"depmap_{g}_n_dependent"] = int(float(H[f"depmap_{g}_n_dependent"]))
    N[f"depmap_{g}_pct_dependent"] = pct(H[f"depmap_{g}_frac_dependent"])
    N[f"depmap_{g}_median"] = r2(H[f"depmap_{g}_median"])
    N[f"depmap_{g}_common_essential"] = H[f"depmap_{g}_common_essential"] == "True"
    N[f"sanger_{g}_median"] = r2(H[f"sanger_{g}_median_scaled_bf"])
    N[f"sanger_{g}_n_dependent"] = int(float(H[f"sanger_{g}_n_dependent"]))
    N[f"sanger_{g}_n_lines"] = int(float(H[f"sanger_{g}_n_lines"]))
N["sanger_RNF113A_pct_dependent"] = r1(100 * N["sanger_RNF113A_n_dependent"] / N["sanger_RNF113A_n_lines"])


# ---------------------------------------------------------------- orthology calls
def call(res, h, m):
    x = O[(O.resource == res) & (O.human == h) & (O.mouse == m)]
    if len(x) != 1:
        raise RuntimeError(f"expected one row for {res} {h} {m}, found {len(x)}")
    return x.iloc[0]


for rel in (113, 115):
    for m, k in (("Rnf113a1", "a1"), ("Rnf113a2", "a2")):
        c = call(f"Ensembl {rel}", "RNF113A", m)
        N[f"ens{rel}_{k}_type"] = c.call
        N[f"ens{rel}_{k}_identity"] = r1(c.identity)
N["ens114_RNF113A"] = call("Ensembl 114", "RNF113A", "none").call
for m, k in (("Rnf113a1", "a1"), ("Rnf113a2", "a2")):
    c = call("Ensembl 114", "RNF113B", m)
    N[f"ens114_RNF113B_{k}_type"] = c.call
    N[f"ens114_RNF113B_{k}_identity"] = r1(c.identity)
c = call("Ensembl Compara 116", "RNF113A", "Rnf113a2")
N["ens116_a2_type"] = c.call
N["ens116_a2_identity"] = r1(c.identity)
d = dict(kv.split("=") for kv in c.detail.split("; "))
N["ens116_a2_goc"] = int(float(d["goc_score"]))
N["ens116_a2_wga"] = r1(d["wga_coverage"])
N["ens116_a2_high_confidence"] = int(d["is_high_confidence"])
c = call("Ensembl Compara 116", "RNF113B", "Rnf113a1")
N["ens116_RNF113B_a1_type"] = c.call
N["ens116_RNF113B_a1_identity"] = r1(c.identity)
d = dict(kv.split("=") for kv in c.detail.split("; "))
N["ens116_RNF113B_a1_high_confidence"] = int(d["is_high_confidence"])
N["ens116_n_one2one"] = int(OC["ens116_one2one_pairs"])
N["ens116_n_one2one_goc0_wga0"] = int(OC["ens116_one2one_goc0_wga0"])
N["ens116_pct_one2one_goc0_wga0"] = round(100 * N["ens116_n_one2one_goc0_wga0"] / N["ens116_n_one2one"], 1)
N["ens116_n_one2one_not_high_conf"] = int(OC["ens116_one2one_not_high_confidence"])
N["ens116_pct_one2one_not_high_conf"] = round(100 * N["ens116_n_one2one_not_high_conf"] / N["ens116_n_one2one"], 1)
N["newens_a2_type"] = call("Ensembl new platform", "RNF113A", "Rnf113a2").call
N["newens_a2_identity"] = r1(call("Ensembl new platform", "RNF113A", "Rnf113a2").identity)
N["newens_a1"] = call("Ensembl new platform", "RNF113A", "Rnf113a1").call
for m, k in (("Rnf113a1", "a1"), ("Rnf113a2", "a2")):
    c = call("Alliance", "RNF113A", m)
    mm = re.search(r"methods=(\d+)/(\d+)", c.detail)
    N[f"alliance_{k}_methods"] = int(mm.group(1))
    N[f"alliance_methods_total"] = int(mm.group(2))
    N[f"alliance_{k}_best"] = c.call == "best score"
    c = call("HCOP", "RNF113A", m)
    N[f"hcop_{k}_sources"] = int(c.call.split()[0])
ncbi = O[(O.resource == "NCBI") & (O.human == "RNF113A")]
N["ncbi_RNF113A_partners"] = ",".join(ncbi.mouse)
mgi = O[(O.resource == "MGI") & (O.human == "RNF113A")]
N["mgi_RNF113A_n_classes"] = int(mgi.call.nunique())
N["mgi_RNF113A_partners"] = ",".join(sorted(mgi.mouse))

# ---------------------------------------------------------------- gene order
N["syn_human_neighbours_n"] = int(SY["human_neighbours_n"])
N["syn_neighbours_on_a1_chr"] = int(SY["neighbour_orthologues_on_mouse_chr_of_Rnf113a1"].split()[0])
N["syn_neighbours_max_kb_from_a1"] = int(SY["neighbour_orthologues_max_kb_from_Rnf113a1"])
N["syn_neighbours_on_a2_chr"] = int(SY["neighbour_orthologues_on_mouse_chr_of_Rnf113a2"])
N["syn_human_RNF113A_NDUFA1_gap_bp"] = int(SY["human_RNF113A_NDUFA1_gap_bp"])
N["syn_mouse_a1_Ndufa1_gap_bp"] = int(SY["mouse_Rnf113a1_Ndufa1_gap_bp"])
N["syn_a2_neighbours_n"] = int(SY["mouse_Rnf113a2_neighbours_n"])
loc = SY["human_location_of_their_orthologues"]
N["syn_a2_neighbours_on_14q24_3"] = int(re.search(r"14 q24\.3: (\d+)", loc).group(1))
N["syn_a2_host"] = SY["mouse_gene_containing_Rnf113a2"]
N["syn_human_BBOF1_RNF113_genes"] = int(SY["gencode_RNF113_genes_within_BBOF1"])
a1loc = SY["mouse_Rnf113a1"]
a2loc = SY["mouse_Rnf113a2"]
N["a2_chr12_mb"] = round(int(re.search(r":(\d+)-", a2loc).group(1)) / 1e6, 2)

# ---------------------------------------------------------------- mouse screens
N["mouse_n_screens"] = int(len(MS))
N["mouse_n_lines"] = int(len(ML))
N["mouse_n_labs"] = int(ML.lab.nunique())
N["mouse_recall_min_pct"] = round(100 * ML.recall.min())
N["mouse_recall_max_pct"] = round(100 * ML.recall.max())
N["mouse_screen_recall_min_pct"] = round(100 * MS.recall.min())   # single screens, before replicates are averaged
N["mouse_screen_recall_max_pct"] = round(100 * MS.recall.max())
MX = pd.read_csv(RES / "mouse_screens_excluded.tsv", sep="\t")
for _, x in MX.iterrows():   # screens that meet the selection rule but are left out
    N[f"mouse_excluded_{x.screen}_recall_pct_{'lfc' if x.score.startswith('log2') else 'mageck'}"] = round(100 * x.recall)
for line in ML.index:
    k = re.sub(r"[^A-Za-z0-9]", "", line)
    N[f"mouse_{k}_a1"] = r2(ML.loc[line, "Rnf113a1"])
    N[f"mouse_{k}_a2"] = r2(ML.loc[line, "Rnf113a2"])
N["mouse_n_a1_depletes"] = int(ML.a1_depletes.sum())
N["mouse_n_a2_depletes"] = int(ML.a2_depletes.sum())
N["mouse_n_a2_below"] = int((~ML.a2_depletes).sum())
N["mouse_n_neither"] = int(ML.neither.sum())
N["mouse_a1_depletes_lines"] = ",".join(ML.index[ML.a1_depletes])
N["mouse_a2_depletes_lines"] = ",".join(ML.index[ML.a2_depletes])
mc = MS[MS.line == "MC38-OVA"].set_index("time_point")
N["mouse_MC38OVA_a1_early"] = r2(mc.loc[1, "Rnf113a1"])
N["mouse_n_a1_above95"] = int(ML.Rnf113a1_above95_any.sum())
dep_lines = ML.a1_depletes
N["mouse_a2_max_in_a1_lines"] = r2(ML.loc[dep_lines, "Rnf113a2"].max())
other = ML[ML.lab != "Lawson 2020"]
N["mouse_other_n_lines"] = int(len(other))
N["mouse_other_n_labs"] = int(other.lab.nunique())
N["mouse_other_max"] = r2(other[["Rnf113a1", "Rnf113a2"]].max().max())
N["mouse_JM8F6_fdr_min"] = r2(min(ML.loc["JM8.F6", "Rnf113a1_fdr_min"], ML.loc["JM8.F6", "Rnf113a2_fdr_min"]))
N["mouse_depletes_threshold"] = 0.5

# ---------------------------------------------------------------- shared Cas9 sites
N["sites_a1_ngg"] = int(SS.loc["Rnf113a1", "ngg_sites"])
N["sites_a1_exact_in_a2"] = int(SS.loc["Rnf113a1", "exact_in_other"])
N["sites_a1_one_mm_in_a2"] = int(SS.loc["Rnf113a1", "one_mismatch"])

out = HERE / "numbers.json"
json.dump(N, open(out, "w"), indent=1, sort_keys=True)
open(out, "a").write("\n")
print(json.dumps(N, indent=1, sort_keys=True))
