"""Collect every number shown on the page into numbers.json (rounding done here)."""
import csv
import json
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def read(name):
    return list(csv.DictReader(open(RES / name), delimiter="\t"))


calls = read("toga_calls.tsv")
summ = read("toga_summary.tsv")
lesions = read("lesions.tsv")
shared = read("shared_lesions.tsv")
loc = read("locus.tsv")
refseq = read("refseq_angptl.tsv")
blast = read("blast_angptl3.tsv")

N = {}
# ---- TOGA calls
N["toga"] = {f"{r['gene']}|{r['group']}": {k: int(r[k]) for k in ["n", "I", "PI", "UL", "L", "M", "PM"]} for r in summ}
fruit = [r for r in calls if r["family"] == "Pteropodidae"]
rous = [r for r in fruit if r["subfamily"] == "Rousettinae"]
other = [r for r in fruit if r["subfamily"] != "Rousettinae"]
N["fruit_bats"] = {
    "assemblies": len(fruit), "rousettine": len(rous), "other": len(other),
    "rousettine_genera": sorted({r["genus"] for r in rous}),
    "other_ANGPTL3_I_or_PI": sum(r["ANGPTL3"] in ("I", "PI") for r in other),
    "other_ANGPTL3_UL": sorted(r["species"] for r in other if r["ANGPTL3"] == "UL"),
    "other_ANGPTL3_L": sum(r["ANGPTL3"] == "L" for r in other),
    "angptl3_L_outside_rousettines": sum(r["ANGPTL3"] == "L" for r in calls if r["subfamily"] != "Rousettinae"),
    "rousettine_DOCK7_I_or_PI": sum(r["DOCK7"] in ("I", "PI") for r in rous),
    "rousettine_DOCK7": dict(Counter(r["DOCK7"] for r in rous)),
    "rousettine_ANGPTL8": dict(Counter(r["ANGPTL8"] for r in rous)),
}
# ---- shared lesions among rousettine bats (unmasked)
N["shared_lesions"] = [{"gene": r["gene"], "exon": int(r["exon"]), "codon": int(r["codon"]), "mut": r["mut"],
                        "change": r["change"], "n_carriers": int(r["n_carriers"]), "n_rousettine": int(r["n_rousettinae"])}
                       for r in shared]
# other unmasked ANGPTL8 stops in fruit bats (those not in the shared-lesion table)
shared_a8_stops = {r["codon"] for r in shared if r["gene"] == "ANGPTL8" and r["mut"] == "STOP"}
N["angptl8_other_stops"] = [{"species": f"{r['dir'].split('__')[0].replace('_', ' ')}", "codon": int(r["codon"]),
                             "change": r["change"]}
                            for r in lesions if r["gene"] == "ANGPTL8" and r["mut"] == "STOP" and r["masked"] == "unmasked"
                            and r["codon"] not in shared_a8_stops]
# unmasked ANGPTL3 lesions of each rousettine and of the two other fruit bats with UL calls
N["angptl3_unmasked_lesions"] = {}
for r in lesions:
    if r["gene"] == "ANGPTL3" and r["masked"] == "unmasked":
        sp = r["dir"].split("__")[0].replace("_", " ")
        N["angptl3_unmasked_lesions"].setdefault(sp, []).append(f"{r['mut']} {r['change']} codon {r['codon']}")

# ---- independent assemblies at the DOCK7 locus


def f(x):
    return None if x == "" else float(x)


N["locus"] = {}
for r in loc:
    N["locus"][r["label"]] = {
        "group": r["group"], "accession": r["accession"], "region_kb": round(int(r["region_len"]) / 1000),
        "region_n": int(r["region_n"]),
        "dock7_cov_pct": round(100 * float(r["dock7_cov"]), 1), "dock7_ident_pct": round(100 * float(r["dock7_ident"]), 1),
        "dock7_fs": int(r["dock7_fs"]), "dock7_st": int(r["dock7_st"]),
        "usp1_cov_pct": round(100 * float(r["usp1_cov"]), 1), "usp1_ident_pct": round(100 * float(r["usp1_ident"]), 1),
        "angptl3_call": r["ANGPTL3_call"], "angptl8_call": r["ANGPTL8_call"],
        **{f"{q}_{k}": (round(100 * f(r[f'{q}_{k}']), 1) if k in ("cov", "ident") and r[f"{q}_{k}"] != "" else
                        (int(float(r[f"{q}_{k}"])) if r[f"{q}_{k}"] != "" else None))
           for q in ["ANGPTL3_ptealecto", "ANGPTL3_h", "ANGPTL8_ptealecto", "ANGPTL8_h"] for k in ["cov", "ident", "fs", "st"]},
        "ANGPTL3_ptealecto_first_res": int(r["ANGPTL3_ptealecto_qs"]) + 1 if r["ANGPTL3_ptealecto_qs"] else None,
        "ANGPTL3_ptealecto_last_res": int(r["ANGPTL3_ptealecto_qe"]) if r["ANGPTL3_ptealecto_qe"] else None,
        "ANGPTL3_h_first_res": int(r["ANGPTL3_h_qs"]) + 1 if r["ANGPTL3_h_qs"] else None,
        "ANGPTL3_h_last_res": int(r["ANGPTL3_h_qe"]) if r["ANGPTL3_h_qe"] else None,
    }
test = [v for v in N["locus"].values() if v["group"] == "test"]
N["locus_summary"] = {
    "test_n": len(test), "test_remnant": sum(v["angptl3_call"] == "remnant" for v in test),
    "test_dock7_full": sum(v["dock7_cov_pct"] >= 99.5 for v in test),
    "remnant_cov_pct_range": [min(v["ANGPTL3_ptealecto_cov"] for v in test), max(v["ANGPTL3_h_cov"] for v in test)],
    "test_angptl8_with_stop": sum((v["ANGPTL8_ptealecto_st"] or 0) > 0 for v in test),
}
# ---- RefSeq annotations and BLASTP
N["refseq"] = {}
for r in refseq:
    N["refseq"].setdefault(r["assembly"], {})[r["member"]] = {"n_models": int(r["n_models"]), "longest_aa": int(r["longest_aa"])}
for a, d in N["refseq"].items():
    d["members_present"] = sum(v["n_models"] > 0 for k, v in d.items() if k.startswith("ANGPTL"))
N["blast"] = {}
for r in blast:
    if r["rank"] == "1":
        N["blast"][r["assembly"]] = {"subject": r["subject"], "pident": round(float(r["pident"]), 1),
                                    "qcov_pct": round(100 * float(r["qcov"])),
                                    "product": r["product"].replace("PREDICTED: ", "").split(" [")[0]}

json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
