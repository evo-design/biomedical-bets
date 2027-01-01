"""Collect every number shown on the page into numbers.json (rounding done here)."""
import csv
import json
import re
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def read(name):
    return list(csv.DictReader(open(RES / name), delimiter="\t"))


calls = read("toga_calls.tsv")
summ = read("toga_summary.tsv")
les = read("lesions.tsv")
c19 = read("codon19.tsv")
reads = read("apoc3_reads.tsv")
models = read("apoc3_models.tsv")
apoa1 = read("apoa1.tsv")
refseq = read("refseq_apoc3.tsv")

N = {}
N["toga"] = {f"{r['gene']}|{r['group']}": {k: int(r[k]) for k in ["n", "I", "PI", "UL", "L", "M", "PM"]} for r in summ}
phy = [r for r in calls if r["family"] == "Phyllostomidae"]
N["toga_phyllostomid"] = {
    "assemblies": len(phy), "species": len({r["species"] for r in phy}),
    "genera": len({r["genus"] for r in phy}),
    "APOC3": dict(Counter(r["APOC3"] for r in phy)),
    "APOA1_I": sum(r["APOA1"] == "I" for r in phy),
    "codon19_stop_genera": sorted({r["genus"] for r in c19}),
    "codon19_stop_n": len(c19),
    "intact": sorted(r["species"] for r in phy if r["APOC3"] == "I"),
    "other_bats_APOC3_L": sorted(r["species"] for r in calls if r["family"] != "Phyllostomidae" and r["APOC3"] == "L"),
}
N["toga_donor_lesions"] = sorted({f"{r['species']} {r['change']}" for r in les
                                  if r["mut"] == "SSM" and r["family"] == "Phyllostomidae" and r["masked"] == "unmasked"})

# assemblies read directly
N["reads"] = {}
for r in reads:
    N["reads"][r["label"]] = {k: r[k] for k in ["group", "family", "query", "first_exon", "split_base", "donor",
                                                 "acceptor2", "spliced_codon", "spliced_aa", "plus33_donor",
                                                 "readthrough_stop_free"]}
    N["reads"][r["label"]]["internal_stops"] = int(r["internal_stops"])
    N["reads"][r["label"]]["model_ident_pct"] = round(100 * float(r["model_ident"]), 1)
leaf = [r for r in reads if r["group"] == "leaf-nosed"]
out = [r for r in reads if r["group"] == "outgroup"]
read_leaf = [r for r in leaf if r["first_exon"] == "1"]
N["reads_summary"] = {
    "leaf_n": len(leaf), "leaf_read": len(read_leaf),
    "leaf_T": sum(r["split_base"] == "T" for r in read_leaf),
    "leaf_TGA_canonical_GT": sum(r["spliced_codon"] == "TGA" and r["donor"] == "GT" for r in read_leaf),
    "leaf_first_exon_missing": sum(r["first_exon"] == "0" for r in leaf),
    "outgroup_n": len(out), "outgroup_read": sum(r["first_exon"] == "1" for r in out),
    "outgroup_CGA": sum(r["spliced_codon"] == "CGA" for r in out),
    "plus33_GT_leaf": sum(r["plus33_donor"] == "GT" for r in read_leaf),
}
# the conserved Trp (human Trp85, motif FS.FW) in each best APOC3 model: W, or a stop
best = {}
for m in models:
    if m["translation"] and (m["label"] not in best or float(m["ident"] or 0) > float(best[m["label"]]["ident"] or 0)):
        if m["query"] != "APOC3_h":
            best[m["label"]] = m
trp = {}
for lab, m in best.items():
    hit = re.search(r"FS.F([W*])", m["translation"])
    trp[lab] = hit.group(1) if hit else ""
N["trp85"] = trp
# stops in the best model other than one at the codon-19 site (right after Leu-Ala-Ser-Val/Ala)
for lab, m in best.items():
    site_stop = int(re.search(r"LAS[VA]\*", m["translation"]) is not None)
    N["reads"][lab]["site_stop_in_model"] = site_stop
    N["reads"][lab]["other_stops"] = N["reads"][lab]["internal_stops"] - site_stop
N["reads_summary"]["leaf_other_stops_read"] = sum(N["reads"][r["label"]]["other_stops"] for r in read_leaf)
N["trp85_stop"] = sorted(k for k, v in trp.items() if v == "*")
h = "".join(l.strip() for l in open(RES / "P02656.fasta")
            if not l.startswith(">"))
N["human_apoc3"] = {"length": len(h), "codon19": h[18], "trp_pos": h.find("FSEFW") + 5}
N["apoa1"] = {"n": len(apoa1), "intact": sum(r["intact"] == "1" for r in apoa1),
              "leaf_intact": sum(r["intact"] == "1" for r in apoa1 if r["group"] == "leaf-nosed"),
              "leaf_n": sum(r["group"] == "leaf-nosed" for r in apoa1)}
N["refseq"] = {r["accession"]: {"species": r["species"], "low_quality": int(r["low_quality"]),
                                "site_residue": r["site_residue"], "length_aa": int(r["length_aa"])} for r in refseq}
N["refseq_n_lq_X"] = sum(r["low_quality"] == "1" and r["site_residue"] == "X" for r in refseq)
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
