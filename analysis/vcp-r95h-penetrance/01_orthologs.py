"""Residue at human VCP position 95 in the NCBI orthologs of VCP and in UniProt mammal VCP records.

Each protein is aligned globally to human VCP (NP_009057.1 for the orthologs, P55072 for UniProt; both 806 residues)
with BLOSUM62, gap open -10 and extend -0.5, and the residue aligned to human Arg95 is read. For NCBI orthologs, the
protein with the best alignment score is kept for each gene (one gene per species). For UniProt, records shorter than
600 residues are skipped as fragments and each accession counts once (several records can come from one species).

Groups: Fereuungulata = the orders Carnivora, Pholidota, Perissodactyla, and Artiodactyla (whales included) in NCBI
Taxonomy (orthologs) or in UniProt's lineage string.

Writes results/orthologs_res95.tsv, results/uniprot_res95.tsv, and results/res95_by_group.tsv.
"""
import csv
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "vcp-r95h-penetrance"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
FER = ("Carnivora", "Pholidota", "Perissodactyla", "Artiodactyla")

al = PairwiseAligner()
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score = -10
al.extend_gap_score = -0.5
al.mode = "global"


def residue_map(human, s):
    a = al.align(human, s)[0]
    hmap = {}
    for (hs, he), (os_, _oe) in zip(*a.aligned):
        for k in range(he - hs):
            hmap[hs + k] = s[os_ + k]
    return a.score, hmap


def describe(human, s):
    score, hmap = residue_map(human, s)
    diffs = [f"{human[i]}{i + 1}{hmap[i]}" for i in sorted(hmap) if hmap[i] != human[i]]
    return {"score": score, "res95": hmap.get(94, "-"), "window_85_105": "".join(hmap.get(i, "-") for i in range(84, 105)),
            "n_aligned": len(hmap), "n_diff": len(diffs), "diffs": ",".join(diffs[:15])}


def group_of(order, cls, lineage):
    if cls == "Mammalia":
        if order in FER:
            return "Fereuungulata", order
        if order in ("Primates", "Rodentia", "Lagomorpha", "Chiroptera", "Eulipotyphla"):
            return "other mammals", order
        if "Metatheria" in lineage or "Prototheria" in lineage:
            return "other mammals", "marsupials and monotremes"
        return "other mammals", "other placentals"
    if cls == "Aves":
        return "non-mammals", "birds"
    if cls in ("Lepidosauria", "Testudines", "Crocodylia") or "Sauropsida" in lineage:
        return "non-mammals", "reptiles"
    if cls == "Amphibia":
        return "non-mammals", "amphibians"
    return "non-mammals", "fishes"


# ---------------- NCBI orthologs ----------------
orth = json.load(open(D / "orthologs.json"))
gene_tax = {str(r["gene"]["gene_id"]): (str(r["gene"]["tax_id"]), r["gene"]["taxname"], r["gene"].get("common_name", ""))
            for r in orth["reports"]}
tax = {r["tax_id"]: r for r in csv.DictReader(open(D / "taxonomy.tsv"), delimiter="\t")}
prots = defaultdict(list)
human = None
for rec in SeqIO.parse(D / "orthologs_protein.faa", "fasta"):
    m = re.search(r"\[GeneID=(\d+)\]", rec.description)
    if not m:
        raise SystemExit(f"no GeneID in {rec.description}")
    prots[m.group(1)].append(rec)
    if rec.id == "NP_009057.1":
        human = str(rec.seq)
if human is None or len(human) != 806 or human[94] != "R":
    raise SystemExit("human VCP NP_009057.1 missing or unexpected")
missing = [g for g in gene_tax if g not in prots]
if missing:
    print(f"WARN {len(missing)} ortholog genes without a protein: {missing[:10]}")

rows = []
for g, recs in prots.items():
    if g not in gene_tax:
        raise SystemExit(f"protein for gene {g} not in the ortholog report")
    best = max(((describe(human, str(r.seq)), r) for r in recs), key=lambda x: x[0]["score"])
    d, r = best
    taxid, name, common = gene_tax[g]
    t = tax[taxid]
    grp, sub = group_of(t["order"], t["class"], t["lineage"])
    rows.append({"gene_id": g, "tax_id": taxid, "species": name, "common_name": common, "class": t["class"],
                 "order": t["order"], "cetacean": "Cetacea" in t["lineage"], "group": grp, "subgroup": sub,
                 "protein": r.id, "length": len(r.seq),
                 "n_proteins": len(recs), **{k: v for k, v in d.items() if k != "score"}})
rows.sort(key=lambda x: (x["group"], x["subgroup"], x["species"]))
with open(RES / "orthologs_res95.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

# ---------------- UniProt ----------------
up_lin = {}
with open(D / "uniprot_vcp_mammalia.tsv") as fh:
    rd = csv.reader(fh, delimiter="\t")
    next(rd)
    for acc, org, lin in rd:
        up_lin[acc] = (org, lin)
uh = str(next(SeqIO.parse(D / "uniprot_P55072.fasta", "fasta")).seq)
if uh != human:
    raise SystemExit("UniProt P55072 differs from NP_009057.1")
urows, seen = [], set()
for rec in SeqIO.parse(D / "uniprot_vcp_mammalia.fasta", "fasta"):
    acc = rec.id.split("|")[1]
    if acc in seen or len(rec.seq) < 600:
        continue
    seen.add(acc)
    org, lin = up_lin[acc]
    order = next((o for o in FER if f"{o} (order)" in lin or f"{o} " in lin), "")
    d = describe(human, str(rec.seq))
    urows.append({"accession": acc, "organism": org, "fereuungulata": bool(order), "order": order,
                  "length": len(rec.seq), **{k: v for k, v in d.items() if k != "score"}})
with open(RES / "uniprot_res95.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(urows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(urows)

# ---------------- summary ----------------
with open(RES / "res95_by_group.tsv", "w") as fo:
    fo.write("source\tgroup\tsubgroup\tresidue\tn\n")
    c = Counter((r["group"], r["subgroup"], r["res95"]) for r in rows)
    for (g, s, a), n in sorted(c.items()):
        fo.write(f"NCBI orthologs\t{g}\t{s}\t{a}\t{n}\n")
    c = Counter(("Fereuungulata" if r["fereuungulata"] else "other mammals", r["order"] or "-", r["res95"]) for r in urows)
    for (g, s, a), n in sorted(c.items()):
        fo.write(f"UniProt\t{g}\t{s}\t{a}\t{n}\n")
print(Counter((r["group"], r["res95"]) for r in rows))
print(Counter((r["fereuungulata"], r["res95"]) for r in urows))
