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
shared = read("toga_shared.tsv")
mp = read("miniprot.tsv")
burden = read("burden_MAP3K15.tsv")

N = {}
cls = Counter(r["MAP3K15"] for r in calls)
cam = [r for r in calls if r["order"] == "Tylopoda"]
genus = Counter(r["species"].split()[0] for r in cam)
other_L = [r for r in calls if r["MAP3K15"] == "L" and r["order"] != "Tylopoda"]
toothed = {"Physeteridae", "Ziphiidae", "Phocoenidae", "Pontoporiidae", "Delphinidae", "Monodontidae", "Iniidae",
           "Lipotidae", "Platanistidae", "Kogiidae"}
groups = {"Tylopoda": "camelids", "Suina": "pigs and peccaries", "Ruminantia": "ruminants",
          "Whippomorpha": "whales and hippos", "Perissodactyla": "horses, rhinos, and tapirs", "Carnivora": "carnivores",
          "Chiroptera": "bats", "Primates": "primates", "Rodentia": "rodents"}
by_group = {}
for r in calls:
    g = groups.get(r["order"], "other mammals")
    by_group.setdefault(g, Counter())[r["MAP3K15"]] += 1
N["toga"] = {
    "assemblies": len(calls), "classes": dict(sorted(cls.items())),
    "intact_any": cls["I"] + cls["PI"],
    "camelid_assemblies": len(cam), "camelid_lost": sum(r["MAP3K15"] == "L" for r in cam),
    "camelid_genera": dict(sorted(genus.items())), "camelid_species": len({" ".join(r["species"].split()[:2]) for r in cam}),
    "camelid_map3k5_intact": sum(r["MAP3K5"] in ("I", "PI") for r in cam),
    "shared_lesions": len(shared), "shared_stops": sum(r["type"] == "STOP" for r in shared),
    "shared_frameshifts": sum(r["type"].startswith("FS") for r in shared),
    "shared_stop_codons": [int(r["codon"]) for r in shared if r["type"] == "STOP"],
    "shared_frameshift_codons": [int(r["codon"]) for r in shared if r["type"].startswith("FS")],
    "shared_frameshift_sizes": [int(r["change"]) for r in shared if r["type"].startswith("FS")],
    "shared_exon4": [f"{r['codon']} {r['type']} {r['change']}" for r in shared if r["exon"] == "4"],
    "other_assemblies": len(calls) - len(cam),
    "other_lost": len(other_L),
    "other_lost_toothed_whales": sum(r["family"] in toothed for r in other_L),
    "other_lost_by_order": dict(sorted(Counter(r["order"] for r in other_L).items())),
    "by_group": {g: dict(sorted(c.items())) | {"n": sum(c.values()), "lost": c["L"]} for g, c in sorted(by_group.items())},
    "xenarthra_uncertain": sum(r["order"] == "Xenarthra" and r["MAP3K15"] == "UL" for r in calls),
}

# independent genome regions (miniprot)
foc = [r for r in mp if r["region_gene"] == "MAP3K15" and r["query"] == "hs_MAP3K15"]
cam_mp = [r for r in foc if r["group"] == "camelid"]
pig = [r for r in foc if r["group"] == "control"][0]
stops = N["toga"]["shared_stop_codons"]
is_stop = lambda c: c in ("TAG", "TGA", "TAA")
para = [r for r in mp if r["region_gene"] == "MAP3K5" and r["query"] == "hs_MAP3K5"]
para_at_focal = [r for r in mp if r["region_gene"] == "MAP3K15" and r["query"] == "hs_MAP3K5" and r["group"] == "camelid"]
N["genomes"] = {
    "camelid_assemblies": len(cam_mp),
    "other_individuals": sum(r["individual"] == "other" for r in cam_mp),
    "with_all_shared_stops": sum(all(is_stop(r[f"codon_{s}"]) for s in stops) for r in cam_mp),
    "frameshifts_min": min(int(r["fs"]) for r in cam_mp), "frameshifts_max": max(int(r["fs"]) for r in cam_mp),
    "stops_min": min(int(r["st"]) for r in cam_mp), "stops_max": max(int(r["st"]) for r in cam_mp),
    "identity_min": round(min(float(r["identity"]) for r in cam_mp), 2),
    "identity_max": round(max(float(r["identity"]) for r in cam_mp), 2),
    "paralog_query_identity_min": round(min(float(r["identity"]) for r in para_at_focal), 2),
    "paralog_query_identity_max": round(max(float(r["identity"]) for r in para_at_focal), 2),
    "pig_frameshifts": int(pig["fs"]), "pig_stops": int(pig["st"]), "pig_identity": round(float(pig["identity"]), 2),
    "pig_codons": [pig[f"codon_{s}"] for s in stops],
    "map3k5_loci": len(para), "map3k5_frameshifts": sum(int(r["fs"]) for r in para),
    "map3k5_stops": sum(int(r["st"]) for r in para),
    "map3k5_identity_min": round(min(float(r["identity"]) for r in para if r["group"] == "camelid"), 3),
    "map3k5_identity_max": round(max(float(r["identity"]) for r in para if r["group"] == "camelid"), 3),
    "map3k5_coverage_min": min(float(r["qcov"]) for r in para),
    "focal_on_chrX": sum(r["chromosome"] == "X" for r in foc),
    "focal_on_chrX_camelid": sum(r["chromosome"] == "X" for r in cam_mp),
    "focal_chromosome_level": sum(r["chromosome"] != "" for r in foc),
    "focal_chromosome_level_camelid": sum(r["chromosome"] != "" for r in cam_mp),
}

# human burden (Open Targets 26.12)


def pick(project, trait, method):
    rows = [r for r in burden if r["projectId"] == project and r["trait"] == trait and r["statisticalMethod"] == method]
    if len(rows) != 1:
        raise SystemExit(f"expected one row for {project} {trait} {method}, found {len(rows)}")
    r = rows[0]
    out = {"p": float(r["p"]), "n": int(r["studySampleSize"])}
    for k, kk in (("beta", "beta"), ("lo", "betaConfidenceIntervalLower"), ("hi", "betaConfidenceIntervalUpper"),
                  ("or", "oddsRatio"), ("carriers", "studyCasesWithQualifyingVariants")):
        if r[kk] not in ("", "nan", "NaN"):
            out[k] = round(float(r[kk]), 4) if k != "carriers" else int(float(r[kk]))
    return out


N["burden"] = {
    "hba1c_m31": pick("REGENERON", "HbA1c measurement", "ADD-WGR-FIRTH_M3.1"),
    "glucose_m31": pick("REGENERON", "glucose measurement", "ADD-WGR-FIRTH_M3.1"),
    "hba1c_m11": pick("REGENERON", "HbA1c measurement", "ADD-WGR-FIRTH_M1.1"),
    "glucose_m11": pick("REGENERON", "glucose measurement", "ADD-WGR-FIRTH_M1.1"),
}
dm = sorted((r for r in burden if r["projectId"] == "AstraZeneca PheWAS Portal" and r["trait"] == "diabetes mellitus"),
            key=lambda r: float(r["p"]))[0]
N["burden"]["diabetes_az"] = {"or": round(float(dm["oddsRatio"]), 2), "p": float(dm["p"]), "n": int(dm["studySampleSize"]),
                              "lo": round(float(dm["oddsRatioConfidenceIntervalLower"]), 2) if dm["oddsRatioConfidenceIntervalLower"] not in ("", "nan") else None,
                              "hi": round(float(dm["oddsRatioConfidenceIntervalUpper"]), 2) if dm["oddsRatioConfidenceIntervalUpper"] not in ("", "nan") else None}
# NCBI RefSeq protein models of the gene in the lineage, and how many NCBI titles low-quality proteins (03b_refseq.py)
rs = read("refseq_models.tsv")
N["refseq"] = {"models": len(rs), "low_quality": sum(r["low_quality"] == "1" for r in rs),
               "low_quality_accessions": [r["accession"] for r in rs if r["low_quality"] == "1"]}
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
