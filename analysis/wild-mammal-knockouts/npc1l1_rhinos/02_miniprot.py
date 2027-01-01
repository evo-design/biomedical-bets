"""Align the query proteins to each genome region with miniprot and read the codons at the shared rhinoceros stops.

For each region in regions.tsv (NPC1L1 loci and loci of its paralog NPC1 in four rhinoceros assemblies that TOGA did
not use, two tapir assemblies, and horse), runs `miniprot --aln -N 3 --outs=0.3` with the human and horse NPC1L1
proteins (NPC1L1 loci) or the human NPC1 protein (NPC1 loci), keeps the best alignment of each query, and records
query coverage, identity (matching / aligned residues), frameshifts and in-frame stop codons (miniprot fs and st tags), the human positions aligned to stop codons,
and, for the human NPC1L1 query, the codon aligned to each human position where TOGA found a stop shared by every
rhinoceros assembly (results/toga_shared.tsv). Writes

  results/miniprot.tsv          one row per region and query
  DATA/wild-mammal-knockouts/npc1l1_rhinos/miniprot/<label>_<gene>.aln   raw alignments

miniprot 0.18 is required and checked (set MINIPROT to its path if it is not on PATH).
"""
import csv
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "wild-mammal-knockouts" / "npc1l1_rhinos"
OUT = D / "miniprot"
OUT.mkdir(parents=True, exist_ok=True)
RES = HERE / "results"
MINIPROT = os.environ.get("MINIPROT") or shutil.which("miniprot") or "miniprot"
QUERIES = {"NPC1L1": ["hs_NPC1L1", "ec_NPC1L1"], "NPC1": ["hs_NPC1"]}
FOCAL_QUERY = "hs_NPC1L1"   # codons are read at human NPC1L1 positions, so only for this query

stops = sorted(int(r["codon"]) for r in csv.DictReader(open(RES / "toga_shared.tsv"), delimiter="\t") if r["type"] == "STOP")
if not stops:
    raise SystemExit("no shared stop codons in results/toga_shared.tsv")
ver = subprocess.run([MINIPROT, "--version"], capture_output=True, text=True, check=True).stdout.strip()
if not re.match(r"0\.18(\D|$)", ver):
    raise SystemExit(f"miniprot 0.18 is required (found {ver!r} at {MINIPROT}); set MINIPROT to a 0.18 binary")
print("miniprot", ver, "| shared stop positions", stops)


def blocks(text):
    """PAF line plus its residue-alignment lines (##ATN, ##ATA, ##AAS, ##AQA; long alignments wrap over several)."""
    out, cur = [], None
    for line in text.splitlines():
        if not line.startswith("##"):
            p = line.split("\t")
            cur = {"paf": p} if len(p) >= 12 else None
            if cur:
                out.append(cur)
        elif cur is not None:
            tag, s = line.split("\t", 1)
            cur[tag[2:]] = cur.get(tag[2:], "") + s
    return out


# chromosome of each locus, from the NCBI sequence titles ("... chromosome X, ..."); empty for unplaced scaffolds
chrom = {}
for c in csv.DictReader(open(D / "regions" / "contigs.tsv"), delimiter="\t"):
    m = re.search(r"chromosome (\w+)", c["title"])
    chrom[c["seq_accession"]] = m.group(1) if m else ""

rows = []
for r in csv.DictReader(open(HERE / "regions.tsv"), delimiter="\t"):
    key = f"{r['label']}_{r['gene']}"
    qfa = OUT / f"q_{r['gene']}.faa"
    with open(qfa, "w") as f:
        for q in QUERIES[r["gene"]]:
            f.write(open(D / "queries" / f"{q}.faa").read())
    aln = subprocess.run([MINIPROT, "-t1", "--aln", "-N", "3", "--outs=0.3", str(D / "regions" / f"{key}.fna"), str(qfa)],
                         capture_output=True, text=True, check=True).stdout
    (OUT / f"{key}.aln").write_text(aln)
    seen = set()
    for b in blocks(aln):
        p = b["paf"]
        q = p[0]
        if q in seen:          # keep the best (first) alignment of each query
            continue
        seen.add(q)
        tags = {x[:2]: x[5:] for x in p[12:] if x[2:5] in (":i:", ":Z:", ":f:")}
        qlen, qs, qe = int(p[1]), int(p[2]), int(p[3])
        atn, ata, aqa = b["ATN"], b["ATA"], b["AQA"]
        pos, stop_pos, codon_at = qs, [], {}
        for i, c in enumerate(aqa):
            if c.isalpha() or c == "*":
                pos += 1
                if ata[i] == "*":
                    stop_pos.append(pos)
                if q == FOCAL_QUERY and pos in stops:
                    codon_at[pos] = atn[i:i + 3].upper()
        rows.append({"label": r["label"], "species": r["species"], "common_name": r["common_name"], "group": r["group"],
                     "assembly": r["assembly"], "assembly_name": r["assembly_name"], "individual": r["individual"],
                     "region_gene": r["gene"], "seq_accession": r["seq_accession"],
                     "chromosome": chrom[r["seq_accession"]], "query": q, "qlen": qlen, "qstart": qs + 1, "qend": qe,
                     "qcov": round((qe - qs) / qlen, 4), "identity": round(int(p[9]) / int(p[10]), 4),
                     "fs": int(tags["fs"]), "st": int(tags["st"]), "stop_positions": ",".join(map(str, stop_pos)),
                     **{f"codon_{s}": codon_at.get(s, "") for s in stops}})
    for q in QUERIES[r["gene"]]:
        if q not in seen:
            raise SystemExit(f"{key}: no alignment for {q}")
    print(key, [(x["query"], x["fs"], x["st"]) for x in rows if x["label"] == r["label"] and x["region_gene"] == r["gene"]])

cols = list(rows[0])
with open(RES / "miniprot.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(sorted(rows, key=lambda x: (x["region_gene"], x["group"], x["label"], x["query"])))
