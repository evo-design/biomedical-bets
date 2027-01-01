"""Search each whole genome for any copy of HVEM, intact or not, outside the locus as well as in it.

Aligns the human HVEM protein (UniProt Q92956) with miniprot to every whole genome in assemblies.tsv (whole_genome =
yes: horse, the two pig assemblies, cattle, and dolphin) and keeps up to 10 alignments whose score is at least 0.3 of
the best. Writes results/genome_hits.tsv: one row per alignment, with the sequence and coordinates, whether it lies in
the HES5-PRXL2B window of results/locus.tsv, query coverage, identity, frameshifts, and in-frame stops (a genome with
no alignment gets one row with rank 0). An intact copy is one covering at least 90% of the protein with no frameshift
or stop.
Runs in SLURM (8 threads, under 40 GB); miniprot 0.18 (MINIPROT).
"""
import csv
import os
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "cetartiodactyl-hvem-loss"
RES = HERE / "results"
MINIPROT = os.environ.get("MINIPROT") or shutil.which("miniprot") or "miniprot"
THREADS = os.environ.get("SLURM_CPUS_PER_TASK", "8")

locus = {r["label"]: r for r in csv.DictReader(open(RES / "locus.tsv"), delimiter="\t")}
q = D / "loci" / "q_HVEM.faa"
rows = []
for a in csv.DictReader(open(HERE / "assemblies.tsv"), delimiter="\t"):
    if a["whole_genome"] != "yes":
        continue
    lab, acc = a["label"], a["accession"]
    cache = D / "loci" / f"{lab}_genome_hvem.paf"
    if not cache.exists():
        run = subprocess.run([MINIPROT, "-t", THREADS, "-N", "10", "--outs=0.3", str(D / "ncbi" / acc / "genomic.fna"),
                              str(q)], capture_output=True, text=True, check=True)
        if "[M::main] Real time" not in run.stderr:          # miniprot finished normally (its closing log line)
            raise SystemExit(f"{lab}: miniprot did not finish:\n{run.stderr[-2000:]}")
        cache.with_suffix(".part").write_text(run.stdout)
        cache.with_suffix(".part").rename(cache)
    lines = [ln.split("\t") for ln in cache.read_text().splitlines() if ln and not ln.startswith("##")]
    if not lines:                         # a result, not an error: no alignment passes miniprot's thresholds
        print(f"WARNING {lab}: no HVEM alignment anywhere in the genome", flush=True)
        rows.append({"label": lab, "group": a["group"], "accession": acc, "rank": 0, "seqid": "", "tstart": "",
                     "tend": "", "strand": "", "in_window": 0, "qstart": "", "qend": "", "qcov": 0, "identity": "",
                     "fs": "", "st": "", "score": "", "intact": 0})
        continue
    L = locus[lab]
    for rank, p in enumerate(lines, 1):
        tags = {x[:2]: x[5:] for x in p[12:] if x[2:5] in (":i:", ":Z:", ":f:")}
        qlen, qs, qe = int(p[1]), int(p[2]), int(p[3])
        ts, te = int(p[7]) + 1, int(p[8])
        in_win = p[5] == L["seqid"] and ts <= int(L["window_end"]) and te >= int(L["window_start"])
        qcov = (qe - qs) / qlen
        fs, st = int(tags["fs"]), int(tags["st"])
        rows.append({"label": lab, "group": a["group"], "accession": acc, "rank": rank, "seqid": p[5], "tstart": ts,
                     "tend": te, "strand": p[4], "in_window": int(in_win), "qstart": qs + 1, "qend": qe,
                     "qcov": round(qcov, 4), "identity": round(int(p[9]) / int(p[10]), 4), "fs": fs, "st": st,
                     "score": int(tags.get("ms", 0)),
                     "intact": int(qcov >= 0.9 and fs == 0 and st == 0)})
    print(lab, [(r["seqid"], r["in_window"], r["qcov"], r["identity"], r["fs"], r["st"]) for r in rows if r["label"] == lab])

with open(RES / "genome_hits.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
