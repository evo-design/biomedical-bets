"""Reads from ABCG8 and three other liver genes in pinniped liver RNA sequencing.

The CDS of ABCG8, ABCG5, ABCB11 (bile salt export pump), and CYP7A1 (cholesterol 7-alpha-hydroxylase) were taken from
the RefSeq models of harbor seal and northern fur seal (liver/cds.fa). Every 25-mer of these CDS, on both strands, that
occurs in only one gene is that gene's marker. A read is assigned to a gene when at least two of its 25-mers are
markers and all of them belong to that gene. Reads were prefiltered when fetched (reads_fetch.sbatch) to those that
contain any 25-mer of the eight CDS, which keeps every read that this rule can assign. For ABCG8 the position of each
read along the fur seal CDS is recorded, to check whether any read covers codon 163. Writes

  results/liver_counts.tsv     one row per run: species, group, reads, reads per gene, and reads per million
  results/liver_abcg8_reads.tsv  the reads assigned to ABCG8, with their first and last positions on the fur seal CDS
  results/liver_site.tsv       per run: ABCG8 reads, and reads that cover the codon 163 site with 10 bases on each side
"""
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "wild-mammal-knockouts" / "abcg8_seals" / "liver"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
GENES = ("ABCG8", "ABCG5", "ABCB11", "CYP7A1")
COMP = str.maketrans("ACGTN", "TGCAN")

cds = {}
name = None
for line in open(D / "cds.fa"):
    if line.startswith(">"):
        name = line[1:].strip()
        cds[name] = ""
    else:
        cds[name] += line.strip()
owner = {}
for name, s in cds.items():
    gene = name.split("|")[0]
    for q in (s, s.translate(COMP)[::-1]):
        for i in range(len(q) - 24):
            owner.setdefault(q[i:i + 25], set()).add(gene)
marker = {k: next(iter(v)) for k, v in owner.items() if len(v) == 1}

fur8 = next(s for n, s in cds.items() if n.startswith("ABCG8|") and "Callorhinus" in n)
fur8_pos = {}
for i in range(len(fur8) - 24):
    fur8_pos.setdefault(fur8[i:i + 25], i)
    fur8_pos.setdefault(fur8[i:i + 25].translate(COMP)[::-1], i)
SITE = fur8.find("CCCCAACCTAAC")          # the codon 163 site on the fur seal CDS (0-based)
assert SITE > 0 and fur8.count("CCCCAACCTAAC") == 1

rows, g8rows = [], []
for r in csv.DictReader(open(HERE / "liver_runs.tsv"), delimiter="\t"):
    run = r["run"]
    nreads = int((D / f"{run}.nreads").read_text().strip())
    counts = dict.fromkeys(GENES, 0)
    n_candidates = 0
    for line in open(D / f"{run}.reads.txt"):
        s = line.strip()
        n_candidates += 1
        hits = {}
        for i in range(len(s) - 24):
            g = marker.get(s[i:i + 25])
            if g:
                hits[g] = hits.get(g, 0) + 1
        if len(hits) == 1:
            g, n = next(iter(hits.items()))
            if n >= 2:
                counts[g] += 1
                if g == "ABCG8":
                    pos = [fur8_pos[s[i:i + 25]] for i in range(len(s) - 24) if s[i:i + 25] in fur8_pos]
                    g8rows.append(dict(run=run, first_pos=min(pos) if pos else "NA",
                                       last_pos=max(pos) + 25 if pos else "NA", seq=s))
    if n_candidates == 0:
        print(f"WARNING: no candidate reads for {run}", file=sys.stderr)
    row = dict(run=run, species=r["species"], common_name=r["common_name"], group=r["group"], reads=nreads,
               candidate_reads=n_candidates)
    for g in GENES:
        row[g] = counts[g]
    for g in GENES:
        row[f"{g}_per_million"] = counts[g] / nreads * 1e6
    row["ABCG8_over_ABCB11"] = counts["ABCG8"] / counts["ABCB11"] if counts["ABCB11"] else float("nan")
    rows.append(row)

with open(RES / "liver_counts.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    for r in rows:
        w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})
g8rows.sort(key=lambda x: (x["run"], str(x["first_pos"]), x["seq"]))
with open(RES / "liver_abcg8_reads.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["run", "first_pos", "last_pos", "seq"], delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(g8rows)
site_rows = []
for r in rows:
    mine = [x for x in g8rows if x["run"] == r["run"] and x["first_pos"] != "NA"]
    span = [x for x in mine if x["first_pos"] <= SITE - 10 and x["last_pos"] >= SITE + 12 + 10]
    site_rows.append(dict(run=r["run"], common_name=r["common_name"], site_on_fur_seal_cds=SITE + 1,
                          abcg8_reads=r["ABCG8"], reads_spanning_site=len(span)))
with open(RES / "liver_site.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(site_rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(site_rows)
print(site_rows)
for r in rows:
    print(r["run"], r["common_name"], r["reads"], [r[g] for g in GENES])
