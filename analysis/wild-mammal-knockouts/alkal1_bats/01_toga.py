"""TOGA gene-loss calls for ALKAL1, its paralog, its receptors, and every other gene, across 681 mammal assemblies.

Reads DL/toga/<order>/<assembly>/loss_summ_data.tsv.gz (GENE rows: Ensembl gene id and status) for every assembly in
toga_assemblies.tsv and writes

  results/toga_assemblies.tsv   one row per assembly: order, species, family, share of genes called intact, the status
                                of the focal genes (ALKAL1, ALKAL2, ALK, LTK, and the neighbors ST18 and RB1CC1), and
                                whether the assembly is in the high-quality placental set
  results/bat_rank.tsv          every gene ranked by (share lost in bats) - (share lost in other placentals), in the
                                high-quality set

High-quality placental set: placental mammals (every TOGA order except Metatheria and Prototheria); one assembly per
species (binomial: TOGA's subspecies labels, such as Canis lupus familiaris and Canis lupus dingo, are merged into their
species), the one with the largest share of its genes called intact (I; most tables list 19,464 genes); species kept if that share is at
least 0.80. "Lost" means a gene-level call of L (lost) or UL (uncertain loss); the denominator is every assembly in
the group, whatever its call.
"""
import bisect
import csv
import gzip
import re
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "wild-mammal-knockouts" / "alkal1_bats" / "dl" / "toga"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

FOCAL = {"ENSG00000196711": "ALKAL1", "ENSG00000189292": "ALKAL2", "ENSG00000171094": "ALK", "ENSG00000062524": "LTK",
         "ENSG00000147488": "ST18", "ENSG00000023287": "RB1CC1"}
HQ_MIN = 0.80
NONPLACENTAL = {"Metatheria", "Prototheria"}
LOST = ("L", "UL")

overview = {r["Assembly name"]: r for r in csv.DictReader(open(DL / "overview.table.tsv"), delimiter="\t")}
assemblies = [r for r in csv.DictReader(open(HERE / "toga_assemblies.tsv"), delimiter="\t")]
if len(assemblies) != 681:
    raise SystemExit(f"expected 681 assemblies, found {len(assemblies)}")


def binomial(label):
    """Genus and species epithet of a TOGA species label; labels such as 'Microcebus sp. 3 GT-2019' are kept whole."""
    w = label.split()
    return label if len(w) > 1 and w[1] == "sp." else " ".join(w[:2])


def family(lineage):
    fam = re.findall(r"\b(\w+idae)\b", lineage or "")
    return fam[-1] if fam else ""


rows, status = [], {}
for a in assemblies:
    f = DL / a["order"] / a["dir"] / "loss_summ_data.tsv.gz"
    calls = {}
    with gzip.open(f, "rt") as fh:
        for line in fh:
            if line.startswith("GENE\t"):
                p = line.rstrip("\n").split("\t")
                calls[p[1]] = p[2]
    if len(calls) < 15000:
        raise SystemExit(f"{f}: only {len(calls)} GENE rows")
    if len(calls) != 19464:
        print(f"note: {a['dir']} has {len(calls)} GENE rows (19,464 in most tables)", flush=True)
    asm = a["dir"].split("__")[-1]
    ov = overview.get(asm, {})
    species = ov.get("Species") or a["dir"].split("__")[0].replace("_", " ")
    c = Counter(calls.values())
    row = {"order": a["order"], "dir": a["dir"], "assembly": asm, "species": species, "binomial": binomial(species),
           "family": family(ov.get("Taxonomic Lineage", "")), "lineage": ov.get("Taxonomic Lineage", ""),
           "n_genes": len(calls), "n_I": c["I"], "intact_share": round(c["I"] / len(calls), 6)}
    for g, sym in FOCAL.items():
        row[sym] = calls.get(g, "NA")
    rows.append(row)
    status[a["dir"]] = calls
    print(f"{a['order']}\t{a['dir']}\t{len(calls)}", flush=True)

# high-quality placental set
best = {}
for r in rows:
    if r["order"] in NONPLACENTAL:
        continue
    k = r["binomial"]
    if k not in best or (r["intact_share"], r["dir"]) > (best[k]["intact_share"], best[k]["dir"]):
        best[k] = r
hq = {r["dir"] for r in best.values() if r["intact_share"] >= HQ_MIN}
for r in rows:
    r["hq"] = int(r["dir"] in hq)
    r["bat"] = int(r["order"] == "Chiroptera")

cols = ["order", "dir", "assembly", "species", "binomial", "family", "n_genes", "n_I", "intact_share", "hq", "bat"] + list(FOCAL.values()) + ["lineage"]
rows.sort(key=lambda r: (r["order"], r["dir"]))
with open(RES / "toga_assemblies.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for r in rows:
        w.writerow({k: r[k] for k in cols})

# genome-wide ranking of bat-specific loss in the high-quality set
bats = sorted(r["dir"] for r in rows if r["hq"] and r["bat"])
others = sorted(r["dir"] for r in rows if r["hq"] and not r["bat"])
genes = sorted(set().union(*(set(status[d]) for d in bats + others)))
rank_rows = []
for g in genes:
    b = sum(status[d].get(g) in LOST for d in bats) / len(bats)
    o = sum(status[d].get(g) in LOST for d in others) / len(others)
    rank_rows.append((g, b, o, b - o))
asc = sorted(round(x[3], 9) for x in rank_rows)
with open(RES / "bat_rank.tsv", "w") as fo:
    fo.write("gene\tbat_lost_share\tother_lost_share\tdifference\trank\n")
    for g, b, o, d in sorted(rank_rows, key=lambda x: (-x[3], x[0])):
        rank = 1 + len(asc) - bisect.bisect_right(asc, round(d, 9))   # ties share the best rank
        fo.write(f"{g}\t{b:.6f}\t{o:.6f}\t{d:.6f}\t{rank}\n")
print(f"assemblies {len(rows)}; high-quality placental species {len(hq)} ({len(bats)} bats, {len(others)} others); genes {len(genes)}")
