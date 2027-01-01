"""Collect every number shown on the page into numbers.json (from results/ only)."""
import csv
import json
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def read(name):
    return list(csv.DictReader(open(RES / name), delimiter="\t"))   # "NA" stays a string


calls = read("toga_calls.tsv")
lesions = read("toga_lesions.tsv")
shared = read("toga_shared.tsv")
mp = read("miniprot.tsv")
burden = read("burden_NPC1L1.tsv")

N = {}
cls = Counter(r["NPC1L1"] for r in calls)
rhino = [r for r in calls if r["family"] == "Rhinocerotidae"]
sister = [r for r in calls if r["family"] in ("Equidae", "Tapiridae")]
rhino_dirs = {r["dir"] for r in rhino}
sister_dirs = {r["dir"] for r in sister}
other_L = [r for r in calls if r["NPC1L1"] == "L" and r["family"] != "Rhinocerotidae"]
groups = {"Rhinocerotidae": "rhinoceroses", "Equidae": "horses and tapirs", "Tapiridae": "horses and tapirs"}
by_group = {}
for r in calls:
    g = groups.get(r["family"], "other mammals")
    by_group.setdefault(g, Counter())[r["NPC1L1"]] += 1
N["toga"] = {
    "assemblies": len(calls), "classes": dict(sorted(cls.items())),
    "rhino_assemblies": len(rhino), "rhino_lost": sum(r["NPC1L1"] == "L" for r in rhino),
    "rhino_genera": dict(sorted(Counter(r["species"].split()[0] for r in rhino).items())),
    "rhino_species": len({" ".join(r["species"].split()[:2]) for r in rhino}),
    "rhino_npc1_intact": sum(r["NPC1"] in ("I", "PI") for r in rhino),
    "mutation_assemblies": sum(r["order"] == "Perissodactyla" for r in calls),   # mutation tables read
    "sister_assemblies": len(sister), "sister_classes": dict(sorted(Counter(r["NPC1L1"] for r in sister).items())),
    "sister_equids": sum(r["family"] == "Equidae" for r in sister),
    "sister_tapirs": sum(r["family"] == "Tapiridae" for r in sister),
    "sister_stops_frameshifts": sum(l["dir"] in sister_dirs and (l["type"] == "STOP" or l["type"].startswith("FS"))
                                    for l in lesions),
    "shared_lesions": len(shared),
    "shared": [f"exon {r['exon']} codon {r['codon']} {r['type']} {r['change']}" for r in shared],
    "shared_stop_codons": [int(r["codon"]) for r in shared if r["type"] == "STOP"],
    "shared_frameshift_codons": [int(r["codon"]) for r in shared if r["type"].startswith("FS")],
    "other_lost": len(other_L),
    "other_lost_species": sorted(r["species"] for r in other_L),
    "by_group": {g: dict(sorted(c.items())) | {"n": sum(c.values()), "lost": c["L"]} for g, c in sorted(by_group.items())},
}
# stops and frameshifts per rhinoceros assembly in TOGA (principal transcript, unmasked)
per = Counter((l["dir"], "stop" if l["type"] == "STOP" else "fs") for l in lesions
              if l["dir"] in rhino_dirs and (l["type"] == "STOP" or l["type"].startswith("FS")))
N["toga"]["rhino_stops_min"] = min(per[(d, "stop")] for d in rhino_dirs)
N["toga"]["rhino_stops_max"] = max(per[(d, "stop")] for d in rhino_dirs)
N["toga"]["rhino_frameshifts_min"] = min(per[(d, "fs")] for d in rhino_dirs)
N["toga"]["rhino_frameshifts_max"] = max(per[(d, "fs")] for d in rhino_dirs)

# genome regions (miniprot)
is_stop = lambda c: c in ("TAG", "TGA", "TAA")
stops = N["toga"]["shared_stop_codons"]
foc = [r for r in mp if r["region_gene"] == "NPC1L1" and r["query"] == "hs_NPC1L1"]
rh = [r for r in foc if r["group"] == "rhino"]
ctl = [r for r in foc if r["group"] == "control"]
npc1 = [r for r in mp if r["region_gene"] == "NPC1" and r["query"] == "hs_NPC1"]
N["genomes"] = {
    "rhino_assemblies": len(rh),
    "rhino_with_shared_stops": sum(all(is_stop(r[f"codon_{s}"]) for s in stops) for r in rh),
    "rhino_frameshifts_min": min(int(r["fs"]) for r in rh), "rhino_frameshifts_max": max(int(r["fs"]) for r in rh),
    "rhino_stops_min": min(int(r["st"]) for r in rh), "rhino_stops_max": max(int(r["st"]) for r in rh),
    "rhino_identity_min": round(min(float(r["identity"]) for r in rh), 2),
    "rhino_identity_max": round(max(float(r["identity"]) for r in rh), 2),
    "sumatran_stop_positions": [int(x) for x in [r["stop_positions"] for r in rh if r["label"] == "dicsum_mdicsum1"][0].split(",")],
    "control_assemblies": len(ctl), "control_frameshifts": sum(int(r["fs"]) for r in ctl),
    "control_stops": sum(int(r["st"]) for r in ctl),
    "control_identity_min": round(min(float(r["identity"]) for r in ctl), 2),
    "control_identity_max": round(max(float(r["identity"]) for r in ctl), 2),
    "control_codons_1186": sorted({r["codon_1186"] for r in ctl}),
    "npc1_loci": len(npc1), "npc1_clean": sum(int(r["fs"]) == 0 and int(r["st"]) == 0 for r in npc1),
    "npc1_rhino_clean": sum(int(r["fs"]) == 0 and int(r["st"]) == 0 for r in npc1 if r["group"] == "rhino"),
    "npc1_stops": sum(int(r["st"]) for r in npc1),
    "npc1_frameshift_max": max(int(r["fs"]) for r in npc1),
    "npc1_identity_min": round(min(float(r["identity"]) for r in npc1), 2),
    "npc1_identity_max": round(max(float(r["identity"]) for r in npc1), 2),
}

# human burden (Open Targets 26.12)


def pick(project, trait, method):
    rows = [r for r in burden if r["projectId"] == project and r["trait"] == trait and r["statisticalMethod"] == method]
    if len(rows) != 1:
        raise SystemExit(f"expected one row for {project} {trait} {method}, found {len(rows)}")
    r = rows[0]
    return {"beta": round(float(r["beta"]), 3), "lo": round(float(r["betaConfidenceIntervalLower"]), 3),
            "hi": round(float(r["betaConfidenceIntervalUpper"]), 3), "p": float(f"{float(r['p']):.3g}"), "n": int(r["studySampleSize"]),
            "carriers": int(float(r["studyCasesWithQualifyingVariants"]))}


N["burden"] = {
    "ldl_m31": pick("REGENERON", "low density lipoprotein cholesterol measurement", "ADD-WGR-FIRTH_M3.1"),
    "total_cholesterol_m31": pick("REGENERON", "total cholesterol measurement", "ADD-WGR-FIRTH_M3.1"),
    "apob_m31": pick("REGENERON", "apolipoprotein B measurement", "ADD-WGR-FIRTH_M3.1"),
}
# NCBI RefSeq protein models of the gene in the lineage, and how many NCBI titles low-quality proteins (03b_refseq.py)
rs = read("refseq_models.tsv")
N["refseq"] = {"models": len(rs), "low_quality": sum(r["low_quality"] == "1" for r in rs),
               "low_quality_accessions": [r["accession"] for r in rs if r["low_quality"] == "1"]}
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
