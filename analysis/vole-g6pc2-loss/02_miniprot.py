"""Genome-wide protein-to-genome alignment of G6PC2 and controls in 13 rodent and primate assemblies, then a relaxed
search of the syntenic SPC25-ABCB11 interval for G6PC2 remnants.

Inputs (DATA/vole-g6pc2-loss/): genomes/<mirror_file> (genomes.tsv), queries.faa (00_fetch_inputs.py). miniprot
(0.18) is taken from $MINIPROT (default "miniprot"); it uses every CPU the process may run on.

1. Genome-wide: miniprot -t <threads> --gff -N 5 -p 0.3 <genome> queries.faa. Queries: human G6PC2, mouse G6pc2,
   the paralogs G6PC1 and G6PC3, and the flanking genes SPC25 and ABCB11.
   The best (rank 1) alignment of the human G6PC2 query is classed by where it lies: on the G6PC1 locus (it overlaps
   the rank-1 G6PC1 alignment), at the G6PC2 locus (same sequence as SPC25 and ABCB11, between them or within 50 kb),
   elsewhere, or absent.
2. Locus: where the rank-1 SPC25 and ABCB11 alignments sit on the same sequence record, the interval from 15 kb before
   the first to 15 kb after the last is cut out, its N bases counted, and searched with miniprot -t 2 --gff -N 10
   -p 0.05 --outs=0.05 using the two G6PC2 queries only.

The genomes are the NCBI FASTA files as downloaded by fetch_data.sh (one record per sequence). Positions are reported
on the NCBI accession; records named <accession>:<start>-<end> (as in split copies) would be converted by adding
<start>.

Writes results/miniprot_hits.tsv (every alignment), results/g6pc2_best.tsv (one row per genome), results/locus.tsv
(one row per alignment in the locus search, plus interval facts), and results/query_lengths.tsv.
"""
import csv
import gzip
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

OWN = DATA / "vole-g6pc2-loss"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
WORK = OWN / "miniprot"
WORK.mkdir(exist_ok=True)
MINIPROT = os.environ.get("MINIPROT", "miniprot")
THREADS = str(len(os.sched_getaffinity(0)))
QUERIES = OWN / "queries.faa"


def read_fasta(path):
    seqs, cur = {}, None
    for line in open(path):
        if line.startswith(">"):
            cur = line[1:].split()[0]
            seqs[cur] = []
        else:
            seqs[cur].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


QSEQ = read_fasta(QUERIES)
QLEN = {k: len(v) for k, v in QSEQ.items()}
with open(RES / "query_lengths.tsv", "w") as fo:
    fo.write("query\tlength\n" + "".join(f"{k}\t{QLEN[k]}\n" for k in sorted(QLEN)))
G6_QUERIES = WORK / "g6pc2_queries.faa"
G6_QUERIES.write_text("".join(f">{k}\n{QSEQ[k]}\n" for k in ("G6PC2", "Mmus_G6PC2")))


def split_record(name):
    """'ACC:start-end' -> (ACC, start); plain names -> (name, 0)."""
    if ":" in name:
        acc, rng = name.rsplit(":", 1)
        a, _b = rng.split("-")
        return acc, int(a)
    return name, 0


def parse_gff(path, label, offset_from_name=True):
    rows = []
    for line in open(path):
        t = line.rstrip("\n").split("\t")
        if len(t) < 9 or t[2] != "mRNA":
            continue
        attr = dict(kv.split("=", 1) for kv in t[8].split(";") if "=" in kv)
        q, qs, qe = attr["Target"].split()
        rec = t[0]
        acc, off = split_record(rec) if offset_from_name else (rec, 0)
        rows.append({"genome": label, "query": q, "rank": int(attr["Rank"]), "record": rec, "accession": acc,
                     "start": int(t[3]) + off, "end": int(t[4]) + off, "rec_start": int(t[3]), "rec_end": int(t[4]),
                     "strand": t[6], "identity": float(attr["Identity"]), "positive": float(attr["Positive"]),
                     "q_start": int(qs), "q_end": int(qe), "qcov": round((int(qe) - int(qs) + 1) / QLEN[q], 4),
                     "frameshifts": int(attr.get("Frameshift", 0)), "stops": int(attr.get("StopCodon", 0))})
    return rows


def run(cmd, out):
    print(" ".join(map(str, cmd)), flush=True)
    with open(out, "w") as fo:
        subprocess.run(list(map(str, cmd)), stdout=fo, check=True)


def get_record(genome, rec):
    op = gzip.open if str(genome).endswith(".gz") else open
    seq, keep = [], False
    with op(genome, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if keep:
                    break
                keep = line[1:].split()[0] == rec
            elif keep:
                seq.append(line.strip())
    s = "".join(seq)
    if not s:
        raise SystemExit(f"{genome}: record {rec} not found")
    return s


genomes = list(csv.DictReader(open(HERE / "genomes.tsv"), delimiter="\t"))
all_hits, best_rows, locus_rows = [], [], []
for g in genomes:
    label = g["label"]
    fasta = OWN / "genomes" / g["mirror_file"]
    gff = WORK / f"{label}.gff"
    run([MINIPROT, "-t", THREADS, "--gff", "-N", "5", "-p", "0.3", fasta, QUERIES], gff)
    hits = parse_gff(gff, label)
    if not hits:
        raise SystemExit(f"{label}: no alignments")
    all_hits += hits
    top = {h["query"]: h for h in hits if h["rank"] == 1}
    g6 = top.get("G6PC2")
    flank = [top.get("SPC25"), top.get("ABCB11")]
    same_rec = all(flank) and flank[0]["record"] == flank[1]["record"]
    where = "absent"
    if g6:
        g1 = top.get("G6PC1")
        if g1 and g1["record"] == g6["record"] and g6["rec_start"] <= g1["rec_end"] and g1["rec_start"] <= g6["rec_end"]:
            where = "G6PC1 locus"
        elif all(flank) and all(f["accession"] == g6["accession"] for f in flank) and \
                min(f["start"] for f in flank) - 50000 <= g6["start"] <= max(f["end"] for f in flank) + 50000:
            where = "G6PC2 locus"
        else:
            where = "elsewhere"
    mm = top.get("Mmus_G6PC2")
    row = {"genome": label, "species": g["species"], "common_name": g["common_name"], "accession": g["accession"],
           "group": g["group"], "g6pc2_where": where}
    for k in ("identity", "qcov", "frameshifts", "stops", "accession", "start", "end"):
        row[f"g6pc2_{k}"] = g6[k] if g6 else ""
    row["mouse_query_identity"] = mm["identity"] if mm else ""
    row["mouse_query_frameshifts"] = mm["frameshifts"] if mm else ""
    row["mouse_query_stops"] = mm["stops"] if mm else ""
    row["g6pc1_identity"] = top["G6PC1"]["identity"] if "G6PC1" in top else ""
    row["flanks_same_record"] = same_rec
    best_rows.append(row)

    if same_rec:
        rec = flank[0]["record"]
        s = get_record(fasta, rec)
        lo = max(0, min(f["rec_start"] for f in flank) - 15000)
        hi = min(len(s), max(f["rec_end"] for f in flank) + 15000)
        reg = s[lo:hi]
        fl = sorted(flank, key=lambda f: f["rec_start"])
        inter = s[fl[0]["rec_end"]:fl[1]["rec_start"] - 1]
        acc, off = split_record(rec)
        lfa = WORK / f"{label}.locus.fa"
        with open(lfa, "w") as fo:
            fo.write(f">{label}_locus\n")
            for i in range(0, len(reg), 80):
                fo.write(reg[i:i + 80] + "\n")
        lgff = WORK / f"{label}.locus.gff"
        run([MINIPROT, "-t", "2", "--gff", "-N", "10", "-p", "0.05", "--outs=0.05", lfa, G6_QUERIES], lgff)
        lh = parse_gff(lgff, label, offset_from_name=False)
        base = {"genome": label, "species": g["species"], "group": g["group"], "accession": acc,
                "interval_start": off + lo + 1, "interval_end": off + hi, "interval_len": len(reg),
                "interval_N": reg.upper().count("N"), "intergenic_len": len(inter),
                "intergenic_N": inter.upper().count("N"), "flank_order": " < ".join(f["query"] for f in fl)}
        if not lh:
            locus_rows.append({**base, "query": "none"})
        for h in lh:
            locus_rows.append({**base, "query": h["query"], "rank": h["rank"], "q_start": h["q_start"],
                               "q_end": h["q_end"], "identity": h["identity"], "frameshifts": h["frameshifts"],
                               "stops": h["stops"], "pos_start": off + lo + h["start"], "pos_end": off + lo + h["end"]})
    print(f"{label}\tG6PC2 {where}\t{row['g6pc2_identity']}\tlocus {'yes' if same_rec else 'no'}", flush=True)


def write(path, rows):
    cols = []
    for r in rows:
        cols += [k for k in r if k not in cols]
    with open(path, "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rows)


for h in all_hits:
    del h["rec_start"], h["rec_end"]
write(RES / "miniprot_hits.tsv", all_hits)
write(RES / "g6pc2_best.tsv", best_rows)
write(RES / "locus.tsv", locus_rows)
print("done")
