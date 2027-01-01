"""Shared helpers for the polya-brakes analysis (gene models, PAS resources, repeats, Snaptron I/O)."""
import gzip, pickle, bisect, subprocess, time, urllib.request, urllib.parse, io, os
from collections import defaultdict
import numpy as np
import pandas as pd

import sys; from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC, ATLAS

BIG = DATA / "polya-brakes"                      # downloads and intermediates for this bet
RES = REPO / "analysis" / "polya-brakes" / "results"
HERE = REPO / "analysis" / "polya-brakes"
SNAP = BIG / "snaptron"
POLYASITE = BIG / "polyasite/atlas.clusters.2.0.GRCh38.96.bed.gz"
POLYADB_HG19 = BIG / "polyadb/extracted/human.PAS.txt"
POLYADB_HG38 = BIG / "polyadb/human.PAS.hg38.tsv"
GTF = PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz"
CLINGEN = PUBLIC / "data" / "clingen" / "ClinGen_gene_curation_list_GRCh38.tsv"
RMSK = PUBLIC / "data" / "hg38_annotations" / "rmsk.txt.gz"
HG38 = str(PUBLIC / "hg38" / "hg38.fa")
GTEX_SAMPLES = SNAP / "gtexv2_samples.tsv"         # Snaptron gtexv2 sample metadata (GTEx v8 SMTSD, SMTSISCH, SMRIN)
UA = {"User-Agent": "polya-brakes-analysis/0.1"}


def load_models():
    return pickle.load(open(BIG / "gene_models.pkl", "rb"))


def canonical(g):
    for tid, t in g["tx"].items():
        if "Ensembl_canonical" in t["tags"]:
            return tid, t
    return None, None


def cds_len(t):
    return sum(e - s + 1 for s, e in t["cds"])


def canonical_introns(t):
    """Introns of a transcript in 5'->3' order. Each: dict(k, s, e (genomic, s<e), donor, acceptor,
    cds_up = CDS bases in exons 1..k, cds_total, lost_frac = fraction of CDS downstream of the intron)."""
    ex = t["exons"]
    strand = t["strand"]
    total = cds_len(t)
    out = []
    cum = 0
    for k in range(len(ex) - 1):
        a, b = ex[k], ex[k + 1]
        # CDS overlap of exon k
        cum += sum(max(0, min(e, a[1]) - max(s, a[0]) + 1) for s, e in t["cds"])
        if strand == "+":
            s, e = a[1] + 1, b[0] - 1
            donor, acceptor = s, e
        else:
            s, e = b[1] + 1, a[0] - 1
            donor, acceptor = e, s
        out.append({"k": k + 1, "s": s, "e": e, "donor": donor, "acceptor": acceptor, "cds_up": cum,
                    "cds_total": total, "lost_frac": (1 - cum / total) if total else np.nan})
    return out


class IntervalIndex:
    """Sorted point index per (chrom, strand) for fast window queries."""

    def __init__(self, df, chrom="chrom", pos="pos", strand="strand"):
        self.d = {}
        for (c, st), g in df.groupby([chrom, strand]):
            g = g.sort_values(pos)
            self.d[(c, st)] = (g[pos].to_numpy(), g.reset_index(drop=True))

    def query(self, c, st, lo, hi):
        if (c, st) not in self.d:
            return None
        p, g = self.d[(c, st)]
        i, j = bisect.bisect_left(p, lo), bisect.bisect_right(p, hi)
        return g.iloc[i:j]


def load_polyasite():
    cols = ["chrom", "start", "end", "id", "tpm", "strand", "frac_samples", "n_protocols", "tpm2", "ann", "signals"]
    df = pd.read_csv(POLYASITE, sep="\t", header=None, names=cols, dtype={"chrom": str})
    df["chrom"] = "chr" + df["chrom"].astype(str)
    df["pos"] = df["id"].str.split(":").str[1].astype(int)  # representative cleavage site (1-based)
    return df


def lift_polyadb():
    """Lift PolyA_DB v3 (hg19) to hg38 with UCSC liftOver; cached."""
    if POLYADB_HG38.exists():
        return pd.read_csv(POLYADB_HG38, sep="\t").drop_duplicates("PAS_ID")
    db = pd.read_csv(POLYADB_HG19, sep="\t", dtype=str)
    db["Position"] = db["Position"].astype(int)
    bed = BIG / "polyadb/hg19.bed"
    with open(bed, "w") as f:
        for _, r in db.iterrows():
            f.write(f"{r['Chromosome']}\t{r['Position']-1}\t{r['Position']}\t{r['PAS_ID']}\t0\t{r['Strand']}\n")
    out, un = BIG / "polyadb/hg38.bed", BIG / "polyadb/unmapped.bed"
    subprocess.run([str(BIG / "tools/liftOver"), str(bed), str(BIG / "tools/hg19ToHg38.over.chain.gz"), str(out), str(un)], check=True)
    lo = pd.read_csv(out, sep="\t", header=None, names=["chrom", "s0", "pos", "PAS_ID", "x", "strand"])
    m = db.merge(lo[["PAS_ID", "chrom", "pos", "strand"]], on="PAS_ID", how="inner")
    m["PSE_num"] = m["PSE"].str.rstrip("%").astype(float)
    m = m.drop_duplicates("PAS_ID")
    m.to_csv(POLYADB_HG38, sep="\t", index=False)
    print(f"PolyA_DB lifted: {len(m)}/{len(db)} sites", flush=True)
    return m


def load_alu():
    rows = []
    with gzip.open(RMSK, "rt") as f:
        for line in f:
            p = line.split("\t")
            if p[12] == "Alu" or p[11] == "SINE" and p[12] == "Alu":
                rows.append((p[5], int(p[6]) + 1, int(p[7]), p[9], p[10]))
    df = pd.DataFrame(rows, columns=["chrom", "start", "end", "strand", "name"])
    idx = {}
    for c, g in df.groupby("chrom"):
        g = g.sort_values("start")
        idx[c] = (g["start"].to_numpy(), g["end"].to_numpy(), np.maximum.accumulate(g["end"].to_numpy()))
    return idx


def overlaps_alu(alu, c, lo, hi):
    if c not in alu:
        return False
    st, en, cummax = alu[c]
    j = bisect.bisect_right(st, hi)
    if j == 0:
        return False
    # any element with start<=hi and end>=lo
    i = bisect.bisect_left(cummax, lo)
    return bool(np.any(en[i:j] >= lo))


def fetch(url, tries=5):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=300) as r:
                return r.read().decode()
        except Exception as e:  # network hiccup: retry, then raise
            if k == tries - 1:
                raise
            print(f"   retry {k+1} {url[:120]} ({e})", flush=True)
            time.sleep(5 * (k + 1))


def parse_snaptron(txt):
    """Return list of dicts: start, end, strand, annotated, motifs, samples(dict rail->count)."""
    lines = txt.rstrip("\n").split("\n")
    out = []
    for ln in lines[1:]:
        p = ln.split("\t")
        if len(p) < 15:
            continue
        sm = {}
        for tok in p[12].split(","):
            if tok:
                a, b = tok.split(":")
                sm[int(a)] = int(b)
        out.append({"start": int(p[3]), "end": int(p[4]), "strand": p[6], "annotated": p[7],
                    "lm": p[8], "rm": p[9], "samples": sm})
    return out
