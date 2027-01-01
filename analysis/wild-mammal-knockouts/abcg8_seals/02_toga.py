"""TOGA calls for ABCG8 and ABCG5 across the 85 carnivore assemblies, with the inactivating mutations of ABCG8.

Reads, for every assembly in toga_assemblies.tsv, DATA/wild-mammal-knockouts/abcg8_seals/toga/<order>/<assembly>/
loss_summ_data.tsv.gz (GENE rows: Ensembl gene id and status) and geneInactivatingMutations.tsv.gz (rows for the ABCG8
reference transcript ENST00000272286, 673 codons), and overview.table.tsv for species, lineage, and contig N50. Each
assembly is placed in one of three groups from its lineage: true seals (Phocidae), eared seals and walrus (Otariidae,
Odobenidae), and other carnivores. One preferred assembly per species is marked: the one with the most intact genes,
then the higher contig N50. Species are binomial names, so that TOGA's subspecies labels (Canis lupus familiaris and
Canis lupus dingo, Odobenus rosmarus and Odobenus rosmarus divergens) count as one species. Writes

  results/toga_calls.tsv   one row per assembly: group, species (TOGA label), binomial, contig N50, intact genes,
                           preferred flag (one per binomial species), ABCG5 and
                           ABCG8 status (I intact, PI partially intact, UL uncertain loss, L lost, M missing,
                           PM partially missing), the ABCG8 event at human codon 163 (if any), whether exon 4 of ABCG8
                           is reported missing, and the unmasked inactivating mutations of ABCG8
"""
import csv
import gzip
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

T = DATA / "wild-mammal-knockouts" / "abcg8_seals" / "toga"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
GENES = {"ENSG00000143921": "ABCG8", "ENSG00000138075": "ABCG5"}
TX = "ENST00000272286"

overview = {r["Assembly name"]: r for r in csv.DictReader(open(T / "overview.table.tsv"), delimiter="\t")}


def binomial(label):
    """Genus and species epithet of a TOGA species label; labels such as 'Microcebus sp. 3 GT-2019' are kept whole."""
    w = label.split()
    return label if len(w) > 1 and w[1] == "sp." else " ".join(w[:2])


def group(lineage):
    if "Phocidae" in lineage:
        return "true seal"
    if "Otariidae" in lineage or "Odobenidae" in lineage:
        return "eared seal or walrus"
    return "other carnivore"


rows = []
for a in csv.DictReader(open(HERE / "toga_assemblies.tsv"), delimiter="\t"):
    d = T / a["order"] / a["dir"]
    asm = a["dir"].split("__")[-1]
    o = overview[asm]
    status, n_intact = {}, 0
    with gzip.open(d / "loss_summ_data.tsv.gz", "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p[0] == "GENE":
                n_intact += p[2] == "I"
                if p[1] in GENES:
                    status[GENES[p[1]]] = p[2]
    if n_intact == 0:
        raise RuntimeError(f"no intact genes read for {asm}")
    c163, exon4_missing, unmasked = [], False, []
    with gzip.open(d / "geneInactivatingMutations.tsv.gz", "rt") as f:
        for line in f:
            if not line.startswith(f"# {TX}."):
                continue
            p = line[2:].rstrip("\n").split("\t")
            if len(p) < 8:
                continue                       # projection summary rows (intact shares and flags)
            chain, exon, codon, event, change, mask = p[1:7]
            if exon == "4" and event == "Missing exon":
                exon4_missing = True
            if codon == "163" and event.startswith("FS"):
                c163.append(f"{event} {change} ({mask})")
            if mask == "unmasked":
                unmasked.append(f"exon {exon} codon {codon} {event} {change}")
    rows.append(dict(group=group(o["Taxonomic Lineage"]), species=o["Species"], binomial=binomial(o["Species"]),
                     common_name=o["Common name"],
                     assembly=asm, accession=o["NCBI accession / source"], contig_n50=int(o["contig N50 (bp)"]),
                     intact_genes=n_intact, ABCG5=status.get("ABCG5", "NA"), ABCG8=status.get("ABCG8", "NA"),
                     codon163_event="; ".join(sorted(set(c163))) or "-", exon4_missing=int(exon4_missing),
                     ABCG8_unmasked="; ".join(sorted(set(unmasked))) or "-"))

best = {}   # one preferred assembly per binomial species (subspecies labels merged)
for r in rows:
    k = r["binomial"]
    if k not in best or (r["intact_genes"], r["contig_n50"]) > (best[k]["intact_genes"], best[k]["contig_n50"]):
        best[k] = r
for r in rows:
    r["preferred"] = int(best[r["binomial"]] is r)

order = {"true seal": 0, "eared seal or walrus": 1, "other carnivore": 2}
rows.sort(key=lambda r: (order[r["group"]], r["species"], r["assembly"]))
cols = ["group", "species", "binomial", "common_name", "assembly", "accession", "contig_n50", "intact_genes", "preferred", "ABCG5",
        "ABCG8", "codon163_event", "exon4_missing", "ABCG8_unmasked"]
with open(RES / "toga_calls.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
for r in rows:
    if r["group"] != "other carnivore" or r["codon163_event"] != "-":
        print(r["group"], r["assembly"], r["preferred"], r["ABCG5"], r["ABCG8"], r["codon163_event"], r["exon4_missing"])
