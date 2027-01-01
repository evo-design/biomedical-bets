"""Collect every number shown on the page into numbers.json (rounding done here)."""
import csv
import json
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def read(name):
    return list(csv.DictReader(open(RES / name), delimiter="\t"))


# Length of the human factor XI query (UniProt P03951), as recorded by miniprot in every F11 alignment.
_qlen = {int(r["qlen"]) for r in read("f11_alignments.tsv") if r["q"] == "F11_h"}
if len(_qlen) != 1:
    raise SystemExit(f"expected one human F11 query length in f11_alignments.tsv, found {sorted(_qlen)}")
HUMAN_F11_LEN = _qlen.pop()

calls = read("toga_calls.tsv")
fam = {r["family"]: r for r in read("toga_family.tsv")}
clades = {r["clade"]: r for r in read("clade_lesions.tsv")}
named = {r["group"]: r for r in read("named_lesions.tsv")}
ev = read("min_events.tsv")
loc = read("f11_locus.tsv")
models = read("refseq_models.tsv")
mini = read("miniopterus_f11.tsv")[0]

N = {}
f11 = Counter(r["F11"] for r in calls)
kl = Counter(r["KLKB1"] for r in calls)
N["toga"] = {
    "assemblies": len(calls),
    "species": len({r["species"] for r in calls}),
    "families": len(fam),
    "F11": dict(sorted(f11.items())),
    "KLKB1": dict(sorted(kl.items())),
    "F11_lost_or_uncertain": f11["L"] + f11["UL"],
    "families_with_F11_L": sorted(f for f, r in fam.items() if int(r["F11_L"]) > 0),
    "n_families_with_F11_L": sum(int(r["F11_L"]) > 0 for r in fam.values()),
    "KLKB1_L_molossidae": int(fam["Molossidae"]["KLKB1_L"]),
    "KLKB1_kept": kl["I"] + kl["PI"],
    "per_family": {f: {"n": int(r["n"]), **{k: int(r[f"F11_{k}"]) for k in ["I", "PI", "UL", "L", "PM"]},
                       "KLKB1_I": int(r["KLKB1_I"]), "KLKB1_PI": int(r["KLKB1_PI"]), "KLKB1_L": int(r["KLKB1_L"])}
                   for f, r in fam.items()},
}
N["clades"] = {c: {"n_assemblies": int(r["n_assemblies"]), "n_carriers": int(r["n_carriers"]), "codon": int(r["codon"]),
                   "exon": int(r["exon"]), "mut": r["mut"], "change": r["change"], "genera": r["genera"].split(",")}
               for c, r in clades.items()}
N["named"] = {g: {"codon": int(r["codon"]), "change": r["change"], "n_group": int(r["n_group"]),
                  "n_carriers": int(r["n_group_carriers"]), "other": r["other_carriers"]} for g, r in named.items()}
N["min_events"] = {f"single_{r['single_assembly_losses']}_emb_{r['emballonuridae']}_mnat_{r['miniopterus_natalensis']}":
                   int(r["min_events"]) for r in ev}
N["min_events_range"] = [min(int(r["min_events"]) for r in ev), max(int(r["min_events"]) for r in ev)]


def num(x):
    return None if x == "" else float(x)


genomes = {}
for r in loc:
    genomes[r["label"]] = {
        "group": r["group"], "family": r["family"], "accession": r["accession"], "call": r["call"],
        "assembly_in_toga": int(r["assembly_in_toga"]), "species_in_toga": int(r["species_in_toga"]),
        "n_near": int(r["n_near"]), "intact_both": int(r["intact_both"]), "region_len": int(r["region_len"]), "region_n": int(r["region_n"]),
        "klkb1_cov": float(r["klkb1_cov"]), "klkb1_ident": float(r["klkb1_ident"]),
        **{f"{q}_{f}": num(r[f"{q}_{f}"]) for q in ["F11_phydis", "F11_h"] for f in ["cov", "ident", "fs", "st", "dist"]},
    }
N["genomes"] = genomes
loss = [g for g in genomes.values() if g["group"] == "loss_independent"]
ctrl = [g for g in genomes.values() if g["group"] == "control"]
N["independent"] = {
    "n": len(loss), "intact": sum(g["call"] == "intact" for g in loss),
    "remnant": sum(g["call"] == "remnant" for g in loss), "not_found": sum(g["call"] == "not found" for g in loss),
    "species_not_in_toga": sum(1 - g["species_in_toga"] for g in loss),
    "assembly_in_toga": sum(g["assembly_in_toga"] for g in loss),
    "not_found_gap_free": sum(g["call"] == "not found" and g["n_near"] == 0 for g in loss),
    "controls": len(ctrl), "controls_intact": sum(g["call"] == "intact" for g in ctrl),
    "controls_intact_both": sum(g["intact_both"] for g in ctrl),
    "n_assemblies": len(genomes), "n_vespertilionidae": sum(g["family"] == "Vespertilionidae" for g in loss),
}
# 01_toga.py scores the Emballonuridae scenario of min_events.tsv as a loss; that rests on the sheath-tailed bat
# assembly(ies) in f11_locus.tsv being remnants, so check it here (03_f11_locus.py runs after 01_toga.py).
emb = [g for g in loss if g["family"] == "Emballonuridae"]
if not emb or any(g["call"] != "remnant" for g in emb):
    raise SystemExit(f"Emballonuridae loss scenario assumes a remnant call; f11_locus.tsv has {[g['call'] for g in emb]}")
# remnant details: lesions and identity of the bat query (range)
rem = [g for g in loss if g["call"] == "remnant"]
if rem:
    ids = [g["F11_phydis_ident"] for g in rem if g["F11_phydis_ident"] is not None]
    dists = [abs(g["F11_phydis_dist"]) for g in rem if g["F11_phydis_dist"] is not None]
    N["independent"]["remnant_ident_range"] = [round(min(ids), 2), round(max(ids), 2)] if ids else None
    N["independent"]["remnant_dist_kb_range"] = [round(min(dists) / 1000, 1), round(max(dists) / 1000, 1)] if dists else None
    fs = [int(g["F11_phydis_fs"]) for g in rem]
    st = [int(g["F11_phydis_st"]) for g in rem]
    N["independent"]["remnant_fs_range"] = [min(fs), max(fs)]
    N["independent"]["remnant_stop_range"] = [min(st), max(st)]
    N["independent"]["remnant_cov_range_pct"] = [round(100 * min(g["F11_phydis_cov"] for g in rem)), round(100 * max(g["F11_phydis_cov"] for g in rem))]
cid = [g["F11_phydis_ident"] for g in ctrl if g["call"] == "intact" and g["F11_phydis_ident"] is not None]
N["independent"]["control_ident_range"] = [round(min(cid), 2), round(max(cid), 2)] if cid else None

f11m = [r for r in models if r["product"].startswith("coagulation factor XI")]
pk = [r for r in models if r["product"].startswith("plasma kallikrein")]
N["raegyp2_refseq"] = {"f11_like_models": len(f11m), "f11_like_len_range": [min(int(r["length_aa"]) for r in f11m),
                                                                              max(int(r["length_aa"]) for r in f11m)],
                       "full_length_f11": sum(not r["product"].endswith("-like") and "-like " not in r["product"]
                                              for r in f11m),
                       "plasma_kallikrein_len": max(int(r["length_aa"]) for r in pk), "human_f11_len": HUMAN_F11_LEN}
N["miniopterus_xp_087669555"] = {"length_aa": int(mini["length_aa"]), "low_quality": int(mini["low_quality"]),
                                 "corrected_stops": int(mini["corrected_genomic_stops"]), "annotation": mini["annotation"]}

with open(HERE / "numbers.json", "w") as fh:
    json.dump(N, fh, indent=1, sort_keys=True)
    fh.write("\n")
print(json.dumps(N["independent"], indent=1))
