"""Collect every number the page cites into numbers.json, from results/ written by steps 01 to 03."""
import csv
import json
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def rows(name):
    return list(csv.DictReader(open(RES / name), delimiter="\t"))


out = {}

# ---- TOGA ----
calls = rows("toga_calls.tsv")
species = rows("toga_species.tsv")
events = rows("toga_events.tsv")
bg = {r["quantity"]: int(r["value"]) for r in rows("toga_background.tsv")}
cls = Counter(r["G6PC2"] for r in calls)
called = [r for r in species if r["G6PC2"] in {"I", "PI", "UL", "L"}]
L_asm = [r for r in calls if r["G6PC2"] == "L"]
passing = [e for e in events if e["passes_noise_check"] == "True"]
multi = [e for e in events if int(e["n_called"]) >= 2]
arv = next(e for e in events if e["clade"] == "Arvicolinae")
das = next(e for e in events if e["clade"] == "Dasyuridae")
out["toga"] = {
    "assemblies": len(calls),
    "assembly_classes": dict(sorted(cls.items())),
    "species_with_call": len(species),
    "species_called": len(called),
    "species_L": sum(r["G6PC2"] == "L" for r in called),
    "species_UL": sum(r["G6PC2"] == "UL" for r in called),
    "L_assemblies": len(L_asm),
    "L_assembly_families": len({r["family"] for r in L_asm}),
    "L_assemblies_by_family": dict(Counter(r["family"] for r in L_asm).most_common()),
    "lost_clades_multi_species": {e["clade"]: int(e["n_called"]) for e in multi},
    "lost_clades_passing": {e["clade"]: int(e["n_called"]) for e in passing},
    "n_lost_clades_passing": len(passing),
    "arvicolinae_genera": int(arv["n_genera"]),
    "arvicolinae_species": arv["species"].split(","),
    "arvicolinae_high_background": arv["high_background_species"],
    "dasyurid_high_background": das["high_background_species"],
    "background_candidates": bg["background_candidates"],
    "background_genes": bg["background_genes_called_100"],
    "species_with_background_rate": bg["species_with_rate"],
    "species_background_above_1pct": bg["species_rate_above_1pct"],
    # assemblies whose mutation tables were read (focal genera of 01_toga.py, less the one without a table)
    "mutation_tables_read": sum(r["species"].split("_")[0] in {
        "Arvicola", "Ellobius", "Microtus", "Myodes", "Ondatra", "Echinops", "Tenrec", "Leontopithecus", "Saguinus",
        "Callithrix", "Callimico", "Rattus", "Mus"} and not r["dir"].endswith("__HLcalJacT") for r in calls),
}

# lesions
shared = rows("toga_shared.tsv")
out["lesions"] = {}
for g in ("Microtus", "Ellobius", "Arvicolinae", "Leontopithecus", "Saguinus", "Tenrec", "Tenrecinae",
          "Leontopithecus_Echinops"):
    sub = [r for r in shared if r["group"] == g]
    out["lesions"][g] = {"n_assemblies": int(sub[0]["n_assemblies"]),
                         "shared": [f"exon {r['exon']} codon {r['codon']} {r['type']} {r['change']}"
                                    for r in sub if r["type"] != "none"]}
les = rows("toga_lesions.tsv")


def lesion_list(sp):
    return sorted({(int(r["codon"]), r["type"], r["change"]) for r in les
                   if r["species"] == sp and r["mask"] == "unmasked" and r["type"] != "ATG"})


out["lesions"]["Echinops_telfairi"] = [f"exon-codon {c} {t} {ch}" for c, t, ch in lesion_list("Echinops_telfairi")]
st = {r["species"]: r["G6PC2"] for r in species}
out["lesions"]["saguinus_calls"] = {s: st[s] for s in ("Saguinus_imperator", "Saguinus_midas", "Saguinus_oedipus")}
out["lesions"]["callitrichine_intact"] = {s: st[s] for s in ("Callimico_goeldii", "Callithrix_pygmaea")}
# every tenrec with a call: the two spiny tenrecs (Tenrecinae) and Microgale talazaci (Oryzorictinae)
out["toga"]["tenrecidae_calls"] = {r["species"]: r["G6PC2"] for r in called if r["family"] == "Tenrecidae"}

# ---- genomes ----
best = rows("g6pc2_best.tsv")
by = {r["genome"]: r for r in best}
voles = [r for r in best if r["group"] in ("vole_new", "vole_second")]
para = [r for r in voles if r["g6pc2_where"] == "G6PC1 locus"]
ids = sorted(float(r["g6pc2_identity"]) for r in para)
full_para = [r for r in para if float(r["g6pc2_qcov"]) == 1.0]
fid = sorted(float(r["g6pc2_identity"]) for r in full_para)
g = {}
for r in best:
    g[r["genome"]] = {k: r[k] for k in ("group", "g6pc2_where", "g6pc2_identity", "g6pc2_qcov", "g6pc2_frameshifts",
                                        "g6pc2_stops", "mouse_query_identity", "g6pc1_identity")}
controls = [r for r in best if r["group"] == "control"]
out["genomes"] = {
    "n_genomes": len(best),
    "n_vole_assemblies": len(voles),
    "n_vole_new": sum(r["group"] == "vole_new" for r in best),
    "n_vole_second": sum(r["group"] == "vole_second" for r in best),
    "vole_best_on_g6pc1": len(para),
    "vole_best_on_g6pc1_identity_min": ids[0],
    "vole_best_on_g6pc1_identity_max": ids[-1],
    "vole_full_length_on_g6pc1": len(full_para),
    "vole_full_length_identity_min": fid[0],
    "vole_full_length_identity_max": fid[-1],
    "vole_g6pc1_query_identity_min": min(float(r["g6pc1_identity"]) for r in full_para),
    "vole_g6pc1_query_identity_max": max(float(r["g6pc1_identity"]) for r in full_para),
    "controls_intact": sum(r["g6pc2_where"] == "G6PC2 locus" and float(r["g6pc2_qcov"]) >= 0.99
                           and r["g6pc2_frameshifts"] == "0" and r["g6pc2_stops"] == "0" for r in controls),
    "n_controls": len(controls),
    "per_genome": g,
}

# ---- locus ----
loc = rows("locus.tsv")
lt = {}
for r in loc:
    if r["query"] != "G6PC2" or r.get("rank") != "1":
        continue
    lt[r["genome"]] = {"group": r["group"], "q_start": int(r["q_start"]), "q_end": int(r["q_end"]),
                       "identity": float(r["identity"]), "frameshifts": int(r["frameshifts"]),
                       "stops": int(r["stops"]), "interval_N": int(r["interval_N"]),
                       "intergenic_kb": round(int(r["intergenic_len"]) / 1000, 1)}
vl = {k: v for k, v in lt.items() if v["group"] in ("vole_new", "vole_second")}
out["locus"] = {
    "per_genome": lt,
    "n_vole_loci": len(vl),
    "vole_loci_gap_free": sum(v["interval_N"] == 0 for v in vl.values()),
    "vole_max_q_end": max(v["q_end"] for v in vl.values()),
    "vole_q_starts": sorted({v["q_start"] for v in vl.values()}),
    "vole_q_ends": sorted({v["q_end"] for v in vl.values()}),
    "vole_intergenic_kb_min": min(v["intergenic_kb"] for v in vl.values()),
    "vole_intergenic_kb_max": max(v["intergenic_kb"] for v in vl.values()),
    "g6pc2_length": {r["query"]: int(r["length"]) for r in rows("query_lengths.tsv")}["G6PC2"],
}

# ---- burden ----
bur = rows("burden.tsv")
reg = {}
for r in bur:
    if r["projectId"] == "REGENERON" and r["statisticalMethod"].endswith("M3.1"):
        trait = "glucose" if "Glucose" in r["diseaseFromSource"] else "hba1c"
        reg[trait] = {"beta": float(r["beta"]), "p_mantissa": float(r["pValueMantissa"]),
                      "p_exponent": int(r["pValueExponent"]), "n": int(r["studySampleSize"]),
                      "p": float(r["pValueMantissa"]) * 10.0 ** int(r["pValueExponent"])}
out["burden"] = reg

with open(HERE / "numbers.json", "w") as fo:
    json.dump(out, fo, indent=1)
    fo.write("\n")
print(json.dumps({k: v for k, v in out.items() if k != "genomes"}, indent=1)[:3000])
