"""Collect every number shown on the page into numbers.json (from results/ and the saved NCBI Gene counts only).

The NCBI Gene counts are read from ncbi_gene_counts.tsv in this folder (saved once by 00_fetch_inputs.py, with the
retrieval date), so that a rerun does not depend on the live database.
"""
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
pairs = read("toga_pairs.tsv")
mp = read("miniprot.tsv")
burden = read("burden_NLRP3.tsv")
alltx = read("toga_lesions_molossid_alltx.tsv")
gene_counts = {r["label"]: int(r["count"]) for r in
               csv.DictReader(open(HERE / "ncbi_gene_counts.tsv"), delimiter="\t")}

N = {}
cls = Counter(r["NLRP3"] for r in calls)
mol = [r for r in calls if r["family"] == "Molossidae"]
mol_dirs = {r["dir"] for r in mol}
bats = [r for r in calls if r["order"] == "Chiroptera"]
other_L = [r for r in calls if r["NLRP3"] == "L" and r["family"] != "Molossidae"]
groups = {"Molossidae": "free-tailed bats"}
by_group = {}
for r in calls:
    g = groups.get(r["family"]) or ("other bats" if r["order"] == "Chiroptera" else "other mammals")
    by_group.setdefault(g, Counter())[r["NLRP3"]] += 1


def per_assembly(dirs, kind):
    c = Counter(l["dir"] for l in lesions if l["dir"] in dirs and
                (l["type"] == "STOP" if kind == "stop" else l["type"].startswith("FS")))
    return {d.split("__")[-1]: c[d] for d in sorted(dirs)}


def short(d):
    return " ".join(d.split("__")[0].split("_")[:2])


N["toga"] = {
    "assemblies": len(calls), "classes": dict(sorted(cls.items())),
    "molossid_assemblies": len(mol), "molossid_lost": sum(r["NLRP3"] == "L" for r in mol),
    "molossid_species": sorted(r["species"] for r in mol),
    "molossid_nlrp12": {r["species"]: r["NLRP12"] for r in mol},
    "molossid_stops": per_assembly(mol_dirs, "stop"), "molossid_frameshifts": per_assembly(mol_dirs, "fs"),
    "molossid_deleted_or_missing_exons": {d.split("__")[-1]: sum(l["dir"] == d and l["type"] in ("Deleted exon", "Missing exon")
                                                                 for l in lesions) for d in sorted(mol_dirs)},
    "bat_assemblies": len(bats), "bat_lost": sum(r["NLRP3"] == "L" for r in bats),
    "other_bats_lost": sorted(r["species"] for r in bats if r["NLRP3"] == "L" and r["family"] != "Molossidae"),
    "other_lost": len(other_L), "other_lost_species": sorted(r["species"] for r in other_L),
    "other_lost_distinct_species": len({" ".join(r["species"].split()[:2]) for r in other_L}),
    "by_group": {g: dict(sorted(c.items())) | {"n": sum(c.values()), "lost": c["L"]} for g, c in sorted(by_group.items())},
    "shared_by_all_three": sum(r["in_all_three"] == "1" for r in pairs),
    "shared_pairs": [f"{short(r['assembly_a'])} + {short(r['assembly_b'])}: exon {r['exon']} codon {r['codon']} "
                     f"{r['type']} {r['change']}" for r in pairs],
}

# the same comparison in every NLRP3 transcript TOGA projects: identical unmasked mutations in Molossus and Tadarida
sets_tx = {}
for x in alltx:
    sets_tx.setdefault(x["transcript"], {}).setdefault(short(x["dir"]), set()).add(
        (x["exon"], x["codon"], x["type"], x["change"]))
shared_mt = {tx.split(".")[0]: sorted(f"exon {e} codon {c} {t} {ch}" for e, c, t, ch in
                                      v.get("Molossus molossus", set()) & v.get("Tadarida brasiliensis", set()))
             for tx, v in sorted(sets_tx.items())}
N["toga"]["molossus_tadarida_identical_by_transcript"] = shared_mt
N["toga"]["nlrp3_transcripts"] = len(shared_mt)
N["toga"]["transcripts_with_identical_molossus_tadarida"] = sum(bool(v) for v in shared_mt.values())
N["toga"]["other_transcripts_without_identical_molossus_tadarida"] = sum(not v for k, v in shared_mt.items()
                                                                          if k != "ENST00000391828")

# genome regions (miniprot)
foc = [r for r in mp if r["region_gene"] == "NLRP3" and r["query"] == "hs_NLRP3"]
bat_q = [r for r in mp if r["region_gene"] == "NLRP3" and r["query"] == "mm_NLRP3"]
znf = {r["label"]: r for r in mp if r["region_gene"] == "NLRP3" and r["query"] == "hs_ZNF496"}
nlrp12 = [r for r in mp if r["region_gene"] == "NLRP12"]
mol_mp = {r["label"]: r for r in foc if r["group"] == "molossid"}
ctl = [r for r in foc if r["group"] == "control"]


def gap(a, b):
    """Distance between two aligned spans (0 if they overlap)."""
    a0, a1, b0, b1 = int(a["tstart"]), int(a["tend"]), int(b["tstart"]), int(b["tend"])
    return max(0, max(a0, b0) - min(a1, b1))


def fsst(r):
    return {"frameshifts": int(r["fs"]), "stops": int(r["st"]), "identity": round(float(r["identity"]), 2),
            "coverage": round(float(r["qcov"]), 2)}


N["genomes"] = {
    "molossid": {k: fsst(r) for k, r in sorted(mol_mp.items())},
    "molossid_bat_query": {r["label"]: fsst(r) for r in bat_q if r["group"] == "molossid"},
    "control_assemblies": len(ctl), "control_frameshifts": sum(int(r["fs"]) for r in ctl),
    "control_stops": sum(int(r["st"]) for r in ctl), "control_coverage_min": min(float(r["qcov"]) for r in ctl),
    "control_identity_min": round(min(float(r["identity"]) for r in ctl), 2),
    "control_identity_max": round(max(float(r["identity"]) for r in ctl), 2),
    "nlrp12_loci": len(nlrp12), "nlrp12_clean": sum(int(r["fs"]) == 0 and int(r["st"]) == 0 for r in nlrp12),
    "nlrp12_coverage_min": min(float(r["qcov"]) for r in nlrp12),
    "nlrp12_identity_min": round(min(float(r["identity"]) for r in nlrp12), 2),
    "nlrp12_identity_max": round(max(float(r["identity"]) for r in nlrp12), 2),
    "znf496_clean": sum(int(r["fs"]) == 0 and int(r["st"]) == 0 for r in znf.values()),
    "znf496_gap_kb_molossid": {k: round(gap(r, znf[k]) / 1000) for k, r in sorted(mol_mp.items())},
    "znf496_gap_kb_control": {r["label"]: round(gap(r, znf[r["label"]]) / 1000) for r in ctl},
    "nlrp3_span_kb": {r["label"]: round((int(r["tend"]) - int(r["tstart"]) + 1) / 1000) for r in foc},
}
N["ncbi_gene"] = gene_counts

# human burden (Open Targets 26.12)


def pick(project, trait, method):
    rows = [r for r in burden if r["projectId"] == project and r["trait"] == trait and r["statisticalMethod"] == method]
    if len(rows) != 1:
        raise SystemExit(f"expected one row for {project} {trait} {method}, found {len(rows)}")
    r = rows[0]
    out = {"beta": round(float(r["beta"]), 3), "p": float(f"{float(r['p']):.3g}"), "n": int(r["studySampleSize"])}
    if r["betaConfidenceIntervalLower"] not in ("", "nan"):
        out["lo"] = round(float(r["betaConfidenceIntervalLower"]), 3)
        out["hi"] = round(float(r["betaConfidenceIntervalUpper"]), 3)
    if r["studyCasesWithQualifyingVariants"] not in ("", "nan"):
        out["carriers"] = int(float(r["studyCasesWithQualifyingVariants"]))
    return out


N["burden"] = {
    "crp_az": pick("AstraZeneca PheWAS Portal", "C-reactive protein measurement", "ptvraredmg"),
    "crp_genebass": pick("Genebass", "C-reactive protein measurement", "pLoF"),
    "crp_gh": pick("Genes & Health", "C-reactive protein measurement", "ADD_B.0.01"),
    "neutrophils_gh": pick("Genes & Health", "neutrophil count", "ADD_B.0.01"),
}
N["burden"]["crp_genebass"]["beta"] = round(float([r for r in burden if r["projectId"] == "Genebass" and
                                                   r["trait"] == "C-reactive protein measurement" and
                                                   r["statisticalMethod"] == "pLoF"][0]["beta"]), 4)
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
