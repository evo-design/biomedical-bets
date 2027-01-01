"""Read APOC3 in seven genome regions: six camelid assemblies and the pig.

For each region (DATA/wild-mammal-knockouts/apoc3_camelids/regions/<label>.fna):

1. miniprot aligns the five query proteins (human, pig, and cattle apoC-III; human and pig apoA-I) to the region with
   relaxed settings suited to a short protein; the best alignment of each query (highest miniprot score) gives query
   coverage, frameshifts (fs), and in-frame stop codons (st).
2. The last coding exon is found by translating the region in six frames and locating the peptide SSLKDYW (human
   apoC-III precursor residues 68-74, which pig, cattle, and the camelid models share). The translation around it is
   aligned to human precursor residues 60-99, and the codon aligned to human glutamate 83 (E83) is read.
3. The 20 residues that pig apoC-III carries at the end of exon 3 (precursor 40-59, TRTAQDALTSVKESEVAQQA) are
   searched for in all six frames of the region by local alignment (BLOSUM62). The best score is compared with the
   best scores of 200 shuffled versions of the same peptide (seed 1) in the same region.

Writes results/genome_checks.tsv (one row per region, with the region length), results/miniprot_best.tsv (one row per
region and query), and results/query_proteins.tsv (the five query sequences).
miniprot is taken from $MINIPROT (default: miniprot on PATH).
"""
import csv
import os
import random
import subprocess
import sys
import tempfile
from pathlib import Path

from Bio import Align
from Bio.Align import substitution_matrices
from Bio.Seq import Seq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "wild-mammal-knockouts" / "apoc3_camelids"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
MINIPROT = os.environ.get("MINIPROT", "miniprot")
MOTIF = "SSLKDYW"
SITE = 83                      # human precursor codon (glutamate)
PIG_SEGMENT = (40, 59)         # pig precursor residues absent from the camelid models
N_SHUFFLE = 200


def readfa(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line)
    return {k: "".join(v).upper() for k, v in seqs.items()}


def one(path):
    return list(readfa(path).values())[0]


queries = {q["label"]: one(D / "queries" / f"{q['label']}.faa")
           for q in csv.DictReader(open(HERE / "queries.tsv"), delimiter="\t")}
human = queries["hs_APOC3"]
pig = queries["ss_APOC3"]
assert human[SITE - 1] == "E" and human[67:74] == MOTIF and pig[39:59] == "TRTAQDALTSVKESEVAQQA"
segment = pig[PIG_SEGMENT[0] - 1:PIG_SEGMENT[1]]

blosum = substitution_matrices.load("BLOSUM62")
local = Align.PairwiseAligner(mode="local", substitution_matrix=blosum, open_gap_score=-11, extend_gap_score=-1)


def six_frames(nt):
    """Yield (strand, frame, protein, nt_of_strand)."""
    for strand, s in (("+", nt), ("-", str(Seq(nt).reverse_complement()))):
        for f in range(3):
            sub = s[f:]
            sub = sub[:len(sub) // 3 * 3]
            yield strand, f, str(Seq(sub).translate()), s


def best_local(peptide, frames):
    return max(local.score(peptide, p.replace("X", "*")) for _, _, p, _ in frames)


def miniprot(region_fa, query_fa):
    out = subprocess.run([MINIPROT, "-t1", "--aln", "-k", "5", "-n", "1", "--outs=0.3", "--outc=0.05", "-N", "5",
                          str(region_fa), str(query_fa)], check=True, capture_output=True, text=True).stdout
    best = {}
    for line in out.splitlines():
        if line.startswith("##") or not line.strip():
            continue
        p = line.split("\t")
        tags = {x[:2]: x[5:] for x in p[12:]}
        rec = {"query": p[0], "qlen": int(p[1]), "qstart": int(p[2]) + 1, "qend": int(p[3]), "strand": p[4],
               "tstart": int(p[7]) + 1, "tend": int(p[8]), "ms": int(tags.get("ms", 0)),
               "fs": int(tags.get("fs", 0)), "st": int(tags.get("st", 0))}
        rec["qcov"] = round((rec["qend"] - rec["qstart"] + 1) / rec["qlen"], 3)
        if p[0] not in best or rec["ms"] > best[p[0]]["ms"]:
            best[p[0]] = rec
    return best


regions = list(csv.DictReader(open(HERE / "regions.tsv"), delimiter="\t"))
rng = random.Random(1)
shuffles = []
for _ in range(N_SHUFFLE):
    s = list(segment)
    rng.shuffle(s)
    shuffles.append("".join(s))

with tempfile.TemporaryDirectory() as tmp:
    qfa = Path(tmp) / "queries.faa"
    qfa.write_text("".join(f">{k}\n{v}\n" for k, v in queries.items()))
    checks, mp_rows = [], []
    for r in regions:
        fa = D / "regions" / f"{r['label']}.fna"
        nt = one(fa)
        best = miniprot(fa, qfa)
        for q in queries:
            b = best.get(q)
            mp_rows.append({"label": r["label"], "query": q,
                            **({k: b[k] for k in ("qlen", "qstart", "qend", "qcov", "strand", "tstart", "tend", "ms",
                                                  "fs", "st")} if b else {"qcov": 0})})
        frames = list(six_frames(nt))
        hits = [(st, f, prot, s, prot.find(MOTIF)) for st, f, prot, s in frames if MOTIF in prot]
        if len(hits) != 1:
            raise SystemExit(f"{r['label']}: {MOTIF} found {len(hits)} times")
        strand, f, prot, s, i = hits[0]
        lo = max(0, i - 12)
        window = prot[lo:i + 40]
        target = human[59:99]                           # precursor residues 60-99
        aln = local.align(window, target)[0]
        site_t, first_t = None, None
        for (t0, t1), (h0, h1) in zip(*aln.aligned):
            if first_t is None:
                first_t = t0                            # first window residue aligned to the human sequence
            for k in range(h1 - h0):
                if 60 + h0 + k == SITE:
                    site_t = t0 + k
        if site_t is None:
            raise SystemExit(f"{r['label']}: no residue aligned to human E83")
        aa_index = lo + site_t                          # residue index in this frame's translation
        codon = s[f + 3 * aa_index:f + 3 * aa_index + 3]
        # last-exon peptide from the first residue aligned to the human sequence to the first stop
        stop_at = prot.find("*", i)
        exon4 = prot[lo + first_t:stop_at + 1]
        after = prot[stop_at + 1:prot.find("*", stop_at + 1) + 1]   # read-through peptide to the next stop
        # residues aligned between the motif and the human C terminus that are stops
        stops_before_end = prot[i:aa_index + 1].count("*")
        seg_score = best_local(segment, frames)
        null = sorted(best_local(x, frames) for x in shuffles)
        checks.append({
            "label": r["label"], "species": r["species"], "common_name": r["common_name"], "group": r["group"],
            "assembly": r["assembly"], "assembly_name": r["assembly_name"], "individual": r["individual"],
            "strand": strand, "site_codon": codon, "site_aa": str(Seq(codon).translate()),
            "stops_motif_to_site": stops_before_end, "exon4_peptide": exon4, "after_stop_peptide": after,
            "region_len": len(nt), "segment_len": len(segment), "n_shuffles": len(null),
            "segment_best_score": seg_score, "segment_null_max": null[-1],
            "segment_null_p95": null[int(0.95 * N_SHUFFLE) - 1],
            "segment_null_rank_p": round((1 + sum(x >= seg_score for x in null)) / (1 + N_SHUFFLE), 4),
            **{f"{q}_{k}": (best[q][k] if q in best else "") for q in ("ss_APOC3", "bt_APOC3", "hs_APOC3", "hs_APOA1",
                                                                        "ss_APOA1") for k in ("qcov", "fs", "st")},
        })
        print(r["label"], codon, exon4, seg_score, null[-1], flush=True)

with open(RES / "genome_checks.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(checks[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(checks)
with open(RES / "query_proteins.tsv", "w", newline="") as fo:   # the query sequences, read by 05_numbers.py
    fo.write("query\tsequence\n" + "".join(f"{k}\t{v}\n" for k, v in queries.items()))
cols = ["label", "query", "qlen", "qstart", "qend", "qcov", "strand", "tstart", "tend", "ms", "fs", "st"]
with open(RES / "miniprot_best.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n", restval="")
    w.writeheader()
    w.writerows(mp_rows)
print("02_genomes.py: done")
