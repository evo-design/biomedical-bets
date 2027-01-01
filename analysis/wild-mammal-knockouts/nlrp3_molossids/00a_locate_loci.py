"""Locate the NLRP3 and NLRP12 loci in each whole assembly; derive the region coordinates in regions.tsv.

    python3 analysis/wild-mammal-knockouts/nlrp3_molossids/00a_locate_loci.py search   # download assemblies, align, write locus_hits.tsv
    python3 analysis/wild-mammal-knockouts/nlrp3_molossids/00a_locate_loci.py check    # regions.tsv must match locus_hits.tsv (no network)
    python3 analysis/wild-mammal-knockouts/nlrp3_molossids/00a_locate_loci.py write    # rewrite the coordinates in regions.tsv

search (run once; about 4.1 GB of downloads, then 30 to 45 s of miniprot per assembly on 48 cores with a peak of about
27 GB, see run_all.sh locate): for each of the six assemblies in regions.tsv, downloads
<accession>_<assembly_name>_genomic.fna.gz from the NCBI FTP site into DATA/wild-mammal-knockouts/nlrp3_molossids/assemblies/, aligns the four query proteins (queries.tsv: human NLRP3, ZNF496, and NLRP12, and
Myotis myotis NLRP3) to the whole assembly with `miniprot -t16 --gff -N 3 --outs=0.3` (miniprot 0.18), and writes
every mRNA record (ranks 1 to 3 of each query) to locus_hits.tsv with its GFF coordinates (1-based, inclusive; they
include the stop codon when one is aligned), score, identity, frameshift and stop counts, and query span.

The region rule: the NLRP3 region spans the rank 1 hits of human NLRP3 and human ZNF496 (the neighboring gene), and
the NLRP12 region the rank 1 hit of human NLRP12, each with 20 kb of flank on both sides. check and write apply the
rule to locus_hits.tsv; check exits with an error if any region in regions.tsv differs. The script also exits with
an error if the rank 1 hits of NLRP3 and ZNF496 are not on the same sequence.

The search of December 28, 2026 (locus_hits.tsv) found one hit (rank 1 only) per query and assembly, and all 12
regions in regions.tsv follow the rule.
"""
import csv
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "wild-mammal-knockouts" / "nlrp3_molossids"
ASM = D / "assemblies"
HITS = HERE / "locus_hits.tsv"
REGIONS = HERE / "regions.tsv"
FLANK = 20000
QUERIES = ["hs_NLRP3", "mm_NLRP3", "hs_ZNF496", "hs_NLRP12"]
RULE = {"NLRP3": ["hs_NLRP3", "hs_ZNF496"], "NLRP12": ["hs_NLRP12"]}
MINIPROT = os.environ.get("MINIPROT") or shutil.which("miniprot") or "miniprot"
FTP = "https://ftp.ncbi.nlm.nih.gov/genomes/all"
COLS = ["label", "assembly", "query", "rank", "seq_accession", "start", "end", "strand", "score", "identity",
        "positive", "frameshifts", "stops", "qstart", "qend"]


def assemblies():
    out = {}
    for r in csv.DictReader(open(REGIONS), delimiter="\t"):
        out[r["label"]] = (r["assembly"], r["assembly_name"])
    return out


def url(acc, name):
    num = acc.split("_")[1].split(".")[0]
    stem = f"{acc}_{name}"
    return f"{FTP}/{acc[:3]}/{num[0:3]}/{num[3:6]}/{num[6:9]}/{stem}/{stem}_genomic.fna.gz"


def download(acc, name):
    dest = ASM / f"{acc}_{name}_genomic.fna.gz"
    if dest.exists() and dest.stat().st_size:
        return dest
    ASM.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    print("get", url(acc, name), flush=True)
    subprocess.run(["curl", "-fsSL", "--retry", "10", "--retry-delay", "20", "--retry-connrefused", "-C", "-",
                    "-o", str(part), url(acc, name)], check=True)       # -C -: resume after an interruption
    subprocess.run(["gzip", "-t", str(part)], check=True)
    part.rename(dest)
    return dest


def search_one(label, acc, name, qfa):
    gff = D / "locus_search" / f"{label}.gff"
    if not (gff.exists() and gff.stat().st_size):
        fa = download(acc, name)
        gff.parent.mkdir(parents=True, exist_ok=True)
        t0 = time.time()
        res = subprocess.run([MINIPROT, "-t16", "--gff", "-N", "3", "--outs=0.3", str(fa), str(qfa)],
                             capture_output=True, text=True, check=True)
        gff.with_suffix(".part").write_text(res.stdout)
        gff.with_suffix(".part").rename(gff)
        print(f"{label}: miniprot {time.time() - t0:.0f} s", flush=True)
    rows = []
    for line in open(gff):
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9 or p[2] != "mRNA":
            continue
        a = dict(x.split("=", 1) for x in p[8].split(";") if "=" in x)
        q, qs, qe = a["Target"].split()
        rows.append({"label": label, "assembly": acc, "query": q, "rank": int(a["Rank"]), "seq_accession": p[0],
                     "start": int(p[3]), "end": int(p[4]), "strand": p[6], "score": int(p[5]),
                     "identity": a["Identity"], "positive": a["Positive"], "frameshifts": int(a.get("Frameshift", 0)),
                     "stops": int(a.get("StopCodon", 0)), "qstart": int(qs), "qend": int(qe)})
    if not rows:
        raise SystemExit(f"{label}: miniprot gave no alignments in {gff}")
    return rows


def search():
    ver = subprocess.run([MINIPROT, "--version"], capture_output=True, text=True, check=True).stdout.strip()
    print("miniprot", ver)
    qfa = D / "locus_search" / "queries.faa"
    qfa.parent.mkdir(parents=True, exist_ok=True)
    with open(qfa, "w") as f:
        for q in QUERIES:
            f.write(open(D / "queries" / f"{q}.faa").read())
    asm = assemblies()
    with ThreadPoolExecutor(3) as ex:
        parts = list(ex.map(lambda kv: search_one(kv[0], kv[1][0], kv[1][1], qfa), asm.items()))
    rows = sorted((r for p in parts for r in p), key=lambda r: (r["label"], QUERIES.index(r["query"]), r["rank"]))
    with open(HITS, "w", newline="") as fo:
        fo.write(f"# miniprot {ver} -t16 --gff -N 3 --outs=0.3, whole assemblies from {FTP}; "
                 f"retrieved {time.strftime('%Y-%m-%d')}\n")
        w = csv.DictWriter(fo, fieldnames=COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("wrote", HITS, len(rows))


def derived():
    best = {}
    for r in csv.DictReader((x for x in open(HITS) if not x.startswith("#")), delimiter="\t"):
        if r["rank"] == "1":
            best[(r["label"], r["query"])] = r
    out = {}
    for label in assemblies():
        for gene, qs in RULE.items():
            hits = [best[(label, q)] for q in qs]
            seqs = {h["seq_accession"] for h in hits}
            if len(seqs) != 1:
                raise SystemExit(f"{label} {gene}: rank 1 hits of {qs} lie on different sequences {sorted(seqs)}")
            out[(label, gene)] = (seqs.pop(), min(int(h["start"]) for h in hits) - FLANK,
                                  max(int(h["end"]) for h in hits) + FLANK)
    return out


def check(write=False):
    want = derived()
    rows = list(csv.DictReader(open(REGIONS), delimiter="\t"))
    bad = []
    for r in rows:
        acc, s, e = want[(r["label"], r["gene"])]
        if (r["seq_accession"], int(r["start"]), int(r["end"])) != (acc, s, e):
            bad.append(f"{r['label']} {r['gene']}: regions.tsv {r['seq_accession']}:{r['start']}-{r['end']}, "
                       f"locus_hits.tsv gives {acc}:{s}-{e}")
            r["seq_accession"], r["start"], r["end"] = acc, s, e
    if write:
        with open(REGIONS, "w", newline="") as fo:
            w = csv.DictWriter(fo, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print("wrote", REGIONS, f"({len(bad)} region(s) changed)")
        for b in bad:
            print("  ", b)
    elif bad:
        raise SystemExit("regions.tsv does not follow from locus_hits.tsv:\n  " + "\n  ".join(bad))
    else:
        print(f"regions.tsv: all {len(rows)} regions follow from locus_hits.tsv")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "check"
    if mode == "search":
        search()
        check()
    elif mode in ("check", "write"):
        check(write=mode == "write")
    else:
        raise SystemExit(__doc__)
