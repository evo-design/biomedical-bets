#!/usr/bin/env python3
"""The 1p32 locus: regional association tracks, genes, and parathyroid chromatin at the two lead variants.

Writes
  results/region_tracks.tsv     -log10 p across chr1:47.5-54.5 Mb (GRCh38) for FinnGen hyperparathyroidism, MVP
                                European hyperparathyroidism, and MVP European and African-ancestry calcium
  results/region_leads.tsv      the strongest variant of each track
  results/genes_window.tsv      GENCODE v44 protein-coding genes in chr1:50.4-52.0 Mb
  results/encode_leads.tsv      for each ENCODE peak file: peaks containing each lead, signal percentile, genome share
  results/encode_window.tsv     peaks in chr1:50.9-51.4 Mb for the figure
"""
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A))
from common import TARGETS  # noqa: E402

D = DATA / "parathyroid-1p32"
R = A / "results"
LEADS = {"rs112174050": TARGETS["rs112174050"]["pos38"], "rs78132596": TARGETS["rs78132596"]["pos38"]}
GENOME_BP = 3_088_269_832  # length of GRCh38 chr1-22, X and Y (sum from the UCSC hg38.fa index)
ENCODE_FILES = {  # accession -> (tissue, mark, donor)
    "ENCFF446LDJ": ("parathyroid adenoma", "H3K27ac", "donor 1"),
    "ENCFF734BIA": ("parathyroid adenoma", "H3K27ac", "donor 2"),
    "ENCFF781DOS": ("parathyroid adenoma", "H3K4me1", "donor 1"),
    "ENCFF475GRY": ("parathyroid adenoma", "H3K4me1", "donor 2"),
    "ENCFF900EEO": ("parathyroid adenoma", "H3K4me2", "donor 1"),
    "ENCFF412JKT": ("parathyroid adenoma", "H3K4me3", "donor 1"),
    "ENCFF426LEZ": ("thyroid", "H3K27ac", ""),
    "ENCFF610FFR": ("kidney", "H3K27ac", ""),
    "ENCFF682YFS": ("stomach", "H3K27ac", ""),
    "ENCFF819NRA": ("testis", "H3K27ac", ""),
    "ENCFF510WDK": ("transverse colon", "H3K27ac", ""),
    "ENCFF022XUW": ("lung", "H3K27ac", ""),
}


def tracks():
    out, leads = [], []
    fg = pd.read_csv(D / "finngen" / "E4_HYPERPARA.region.tsv", sep="\t")
    sets = [("FinnGen hyperparathyroidism", fg.pos.values, fg.mlogp.values, fg.rsids.values)]
    for acc, name in (("GCST90475693", "MVP EUR hyperparathyroidism"), ("GCST90475176", "MVP EUR calcium"),
                      ("GCST90475175", "MVP AFR calcium")):
        g = pd.read_csv(D / "gwascat" / f"{acc}.region.tsv", sep="\t", dtype=str)
        g = g[g.p_value.notna() & (g.p_value != "NA")]
        p = g.p_value.astype(float).clip(lower=1e-300)
        rs = g["rsid"] if "rsid" in g else g["variant_id"]
        sets.append((name, g.base_pair_location.astype(int).values, -np.log10(p.values), rs.values))
    for name, pos, ml, rs in sets:
        df = pd.DataFrame({"track": name, "pos": pos, "mlogp": ml, "rsid": rs})
        i = df.mlogp.idxmax()
        leads.append(df.loc[i].to_dict())
        df = df[df.mlogp >= 1.0]                      # keep the plotted points; the null cloud below p 0.1 is dropped
        out.append(df)
    T = pd.concat(out).sort_values(["track", "pos", "rsid"]).drop_duplicates(["track", "pos"])
    T.to_csv(R / "region_tracks.tsv", sep="\t", index=False, float_format="%.4f")
    pd.DataFrame(leads).to_csv(R / "region_leads.tsv", sep="\t", index=False, float_format="%.4f")


def genes():
    rows = []
    with gzip.open(PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as f:
        for line in f:
            if not line.startswith("chr1\t"):
                continue
            t = line.split("\t")
            if t[2] != "gene" or 'gene_type "protein_coding"' not in t[8]:
                continue
            s, e = int(t[3]), int(t[4])
            if e < 50_400_000 or s > 52_000_000:
                continue
            name = t[8].split('gene_name "')[1].split('"')[0]
            rows.append({"gene": name, "start": s, "end": e, "strand": t[6]})
    G = pd.DataFrame(rows).sort_values("start")
    G.to_csv(R / "genes_window.tsv", sep="\t", index=False)
    return G


def merged_bp(df):
    tot = 0
    for _, g in df.sort_values(["chrom", "start"]).groupby("chrom"):
        s, e = g.start.values, g.end.values
        cur_s, cur_e = s[0], e[0]
        for a, b in zip(s[1:], e[1:]):
            if a > cur_e:
                tot += cur_e - cur_s
                cur_s, cur_e = a, b
            else:
                cur_e = max(cur_e, b)
        tot += cur_e - cur_s
    return tot


def encode(G):
    cd = G[G.gene == "CDKN2C"].iloc[0]
    tss = cd.start if cd.strand == "+" else cd.end
    rows, win = [], []
    for acc, (tissue, mark, donor) in ENCODE_FILES.items():
        df = pd.read_csv(D / "encode" / f"{acc}.bed.gz", sep="\t", header=None, usecols=[0, 1, 2, 6],
                         names=["chrom", "start", "end", "signal"])
        meta = json.load(open(D / "encode" / f"{acc}.json"))
        if meta.get("assembly") != "GRCh38":
            raise RuntimeError(f"{acc} is not GRCh38")
        share = merged_bp(df) / GENOME_BP
        sig = df.signal.values
        rec = {"accession": acc, "tissue": tissue, "mark": mark, "donor": donor, "n_peaks": len(df), "genome_share": share,
               "output_type": meta.get("output_type", "")}
        for name, pos in LEADS.items():
            hit = df[(df.chrom == "chr1") & (df.start < pos) & (df.end >= pos)]   # BED is 0-based half-open
            if len(hit):
                h = hit.sort_values("signal", ascending=False).iloc[0]
                rec[f"{name}_peak"] = f"chr1:{h.start + 1}-{h.end}"
                rec[f"{name}_signal"] = h.signal
                rec[f"{name}_top_pct"] = 100 * (sig >= h.signal).mean()
            else:
                rec[f"{name}_peak"] = ""
                rec[f"{name}_signal"] = np.nan
                rec[f"{name}_top_pct"] = np.nan
        prom = df[(df.chrom == "chr1") & (df.start < tss + 1000) & (df.end >= tss - 1000)]
        rec["cdkn2c_promoter_peak"] = bool(len(prom))
        rows.append(rec)
        w = df[(df.chrom == "chr1") & (df.end >= 50_900_000) & (df.start <= 51_400_000)].copy()
        w["accession"], w["tissue"], w["mark"], w["donor"] = acc, tissue, mark, donor
        win.append(w)
    E = pd.DataFrame(rows)
    E.to_csv(R / "encode_leads.tsv", sep="\t", index=False, float_format="%.5g")
    pd.concat(win).sort_values(["accession", "start"]).to_csv(R / "encode_window.tsv", sep="\t", index=False)
    print(E.to_string())


def main():
    tracks()
    G = genes()
    encode(G)


if __name__ == "__main__":
    main()
