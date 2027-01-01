"""Read the four NCBI RefSeq camelid APOC3 protein models and align them to human and pig apoC-III.

Reads DATA/wild-mammal-knockouts/apoc3_camelids/refseq/<accession>.gp (GenPept text) and writes results/refseq_models.tsv: length,
definition line, the model-evidence notes ("corrected ... genomic stop codon"), the position of the substituted
residue (X), the residues before it, and, from a global alignment to the human precursor (BLOSUM62), the human
residues that have no counterpart in the model and the human residue aligned to the X.
"""
import csv
import re
import sys
from pathlib import Path

from Bio import Align
from Bio.Align import substitution_matrices

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "wild-mammal-knockouts" / "apoc3_camelids"
RES = HERE / "results"
RES.mkdir(exist_ok=True)


def one(path):
    return "".join(x.strip() for x in open(path) if not x.startswith(">")).upper()


human = one(D / "queries" / "hs_APOC3.faa")
aligner = Align.PairwiseAligner(mode="global", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                                open_gap_score=-11, extend_gap_score=-1, end_gap_score=0)

rows = []
for m in csv.DictReader(open(HERE / "refseq_models.tsv"), delimiter="\t"):
    txt = open(D / "refseq" / f"{m['accession']}.gp").read()
    length = int(re.search(r"LOCUS\s+\S+\s+(\d+) aa", txt).group(1))
    version = re.search(r"VERSION\s+(\S+)", txt).group(1)
    definition = re.sub(r"\s+", " ", re.search(r"DEFINITION\s+(.+?)\nACCESSION", txt, re.S).group(1)).strip()
    comment = re.sub(r"\s+", " ", re.search(r"COMMENT\s+(.+?)\nFEATURES", txt, re.S).group(1))
    stopnote = re.search(r"corrected (\d+) genomic stop codons?", comment)
    seq = "".join(re.findall(r"^\s+\d+ (.+)$", txt.split("ORIGIN")[-1], re.M)).replace(" ", "").upper()
    if len(seq) != length:
        raise SystemExit(f"{m['accession']}: sequence length {len(seq)} != {length}")
    x = seq.find("X") + 1
    aln = aligner.align(seq.replace("X", "*"), human)[0]
    mapped = {}
    for (s0, s1), (h0, h1) in zip(*aln.aligned):
        for k in range(s1 - s0):
            mapped[h0 + k + 1] = s0 + k + 1
    missing = [h for h in range(1, len(human) + 1) if h not in mapped]
    # longest run of human residues without a counterpart, excluding the ends
    runs, cur = [], []
    for h in missing:
        if cur and h != cur[-1] + 1:
            runs.append(cur)
            cur = []
        cur.append(h)
    if cur:
        runs.append(cur)
    internal = [r for r in runs if r[0] > 1 and r[-1] < len(human)]
    gap = max(internal, key=len) if internal else []
    human_at_x = [h for h, s in mapped.items() if s == x]
    # the gap's placement is ambiguous by a few residues: score every placement of a gap of the same length in an
    # otherwise ungapped alignment of the model (up to the X) with the human precursor, and keep all best placements
    L = len(gap)
    pre = seq[:x - 1]
    blosum = aligner.substitution_matrix
    scores = {}
    for g in range(2, len(pre) + 1):          # model residues 1..g-1 face human 1..g-1, the rest face human g+L..
        s = sum(blosum[a][b] for a, b in zip(pre[:g - 1], human[:g - 1]))
        s += sum(blosum[a][b] for a, b in zip(pre[g - 1:], human[g - 1 + L:]))
        scores[g] = s
    top = max(scores.values())
    best_starts = sorted(g for g, s in scores.items() if s == top)
    rows.append({"accession": version, "species": m["species"], "length": length,
                 "low_quality": "LOW QUALITY PROTEIN" in definition,
                 "corrected_genomic_stops": int(stopnote.group(1)) if stopnote else 0,
                 "x_position": x, "residues_before_x": x - 1, "human_residue_at_x": human_at_x[0] if human_at_x else "",
                 "human_gap_start": gap[0] if gap else "", "human_gap_end": gap[-1] if gap else "",
                 "human_gap_len": len(gap), "gap_start_min": best_starts[0], "gap_start_max": best_starts[-1],
                 "gap_end_max": best_starts[-1] + L - 1, "sequence": seq, "definition": definition})
    print(version, length, x, human_at_x, gap[:1], gap[-1:], flush=True)

with open(RES / "refseq_models.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
