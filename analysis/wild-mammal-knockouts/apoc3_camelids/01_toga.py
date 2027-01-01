"""TOGA calls for APOC3 across 681 mammal assemblies, and the inactivating mutations of the even-toed ungulates.

Reads DATA/wild-mammal-knockouts/apoc3_camelids/toga/<order>/<assembly>/loss_summ_data.tsv.gz (GENE rows: Ensembl gene id and status)
for every assembly in toga_assemblies.tsv, and geneInactivatingMutations.tsv.gz for the camelid (Tylopoda), pig and
peccary (Suina), ruminant (Ruminantia), and whale and hippo (Whippomorpha) assemblies. Writes

  results/toga_calls.tsv       one row per assembly: order, family, species, contig N50, and the status of APOC3 and
                               of its neighbor APOA1 (I intact, PI partially intact, UL uncertain loss, L lost,
                               M missing, PM partially missing, PG paralogous projection, NA no call)
  results/toga_lesions.tsv     every inactivating mutation (masked or not) in the APOC3 reference transcript
                               ENST00000227667 (99 codons) for the assemblies whose mutation tables were read, with
                               TOGA's share of intact codons for the projection
  results/toga_shared.tsv      the unmasked mutations found in every camelid assembly
"""
import csv
import gzip
import re
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

T = DATA / "wild-mammal-knockouts" / "apoc3_camelids" / "toga"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

GENES = {"ENSG00000110245": "APOC3", "ENSG00000118137": "APOA1"}
TX = "ENST00000227667.APOC3"
MUT_ORDERS = ("Tylopoda", "Suina", "Ruminantia", "Whippomorpha")
FOCAL_ORDER = "Tylopoda"

overview = {r["Assembly name"]: r for r in csv.DictReader(open(T / "overview.table.tsv"), delimiter="\t")}
assemblies = list(csv.DictReader(open(HERE / "toga_assemblies.tsv"), delimiter="\t"))
if len(assemblies) != 681:
    raise SystemExit(f"expected 681 assemblies, found {len(assemblies)}")


def family(lineage):
    fam = re.findall(r"\b(\w+idae)\b", lineage or "")
    return fam[-1] if fam else ""


rows, lesions = [], []
for a in assemblies:
    d = T / a["order"] / a["dir"]
    calls, ngene = {}, 0
    with gzip.open(d / "loss_summ_data.tsv.gz", "rt") as fh:
        for line in fh:
            if line.startswith("GENE\t"):
                ngene += 1
                p = line.rstrip("\n").split("\t")
                if p[1] in GENES:
                    calls[GENES[p[1]]] = p[2]
    if ngene < 15000:
        raise SystemExit(f"{d}: only {ngene} GENE rows")
    asm = a["dir"].split("__")[-1]
    ov = overview.get(asm, {})
    rows.append({"order": a["order"], "dir": a["dir"], "assembly": asm,
                 "species": ov.get("Species") or a["dir"].split("__")[0].replace("_", " "),
                 "common_name": ov.get("Common name", ""), "family": family(ov.get("Taxonomic Lineage", "")),
                 "accession": ov.get("NCBI accession / source", ""), "contig_n50": ov.get("contig N50 (bp)", ""),
                 "APOC3": calls.get("APOC3", "NA"), "APOA1": calls.get("APOA1", "NA")})
    if a["order"] in MUT_ORDERS:
        intact = {}
        muts = []
        with gzip.open(d / "geneInactivatingMutations.tsv.gz", "rt") as fh:
            for line in fh:
                if not line.startswith(f"# {TX}\t"):
                    continue
                p = line[2:].rstrip("\n").split("\t")
                if len(p) == 3 and p[2].startswith("INTACT_CODONS_PROP"):
                    intact[p[1]] = float(p[2].split()[1])
                    continue
                if len(p) < 8 or not p[2].isdigit():
                    continue          # other summary lines (INTACT_PERC ...)
                muts.append({"order": a["order"], "dir": a["dir"], "projection": p[1], "exon": int(p[2]),
                             "codon": int(p[3]), "type": p[4], "change": p[5], "mask": p[6]})
        for m in muts:
            m["intact_codons_prop"] = intact.get(m["projection"], "")
        lesions += muts
    print(f"{a['order']}\t{a['dir']}\t{calls.get('APOC3', 'NA')}", flush=True)

cols = list(rows[0])
rows.sort(key=lambda r: (r["order"], r["dir"]))
with open(RES / "toga_calls.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

lesions.sort(key=lambda r: (r["order"], r["dir"], r["exon"], r["codon"], r["type"], r["change"], r["projection"]))
with open(RES / "toga_lesions.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=["order", "dir", "projection", "exon", "codon", "type", "change", "mask",
                                       "intact_codons_prop"], delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(lesions)

# unmasked lesions present in every camelid assembly
focal = sorted(r["dir"] for r in rows if r["order"] == FOCAL_ORDER)
sets = {d: {(x["exon"], x["codon"], x["type"], x["change"]) for x in lesions if x["dir"] == d and x["mask"] == "unmasked"}
        for d in focal}
shared = set.intersection(*sets.values())
with open(RES / "toga_shared.tsv", "w") as fo:
    fo.write("exon\tcodon\ttype\tchange\tn_assemblies\n")
    for e, c, t, ch in sorted(shared, key=lambda x: (x[1], x[0])):
        fo.write(f"{e}\t{c}\t{t}\t{ch}\t{len(focal)}\n")
print("APOC3 classes:", dict(Counter(r["APOC3"] for r in rows)))
print(f"camelid assemblies {len(focal)}; shared unmasked lesions {sorted(shared)}")
