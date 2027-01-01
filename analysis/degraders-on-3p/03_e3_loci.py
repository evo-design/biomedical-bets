#!/usr/bin/env python3
"""Loci of E3 substrate receptors used in degraders (GENCODE v44 midpoints on UCSC hg38 bands, from 01_extract.py genes.tsv),
cross-checked against NCBI Gene map_location. Writes results/e3_loci.tsv, results/numbers_loci.json, and results/cytoband_chr3.tsv (UCSC bands of chromosome 3)."""
import gzip, json, os
import pandas as pd
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC, ATLAS  # noqa: E402,F401
HERE = os.path.dirname(os.path.abspath(__file__))
G = pd.read_csv(DATA / "degraders-on-3p" / "extract" / "genes.tsv", sep="\t").set_index("symbol")
E3 = ["CRBN", "VHL", "DCAF1", "DCAF15", "DCAF16", "DCAF11", "KEAP1", "RNF4", "RNF114", "FEM1B", "KLHDC2", "MDM2", "BIRC2",
      "TRIM21", "AHR", "XIAP", "FBXO22"]
ncbi = {}
with gzip.open(PUBLIC / "raw" / "Homo_sapiens.gene_info.gz", "rt") as f:
    for line in f:
        p = line.rstrip("\n").split("\t")
        if p[2] in E3:
            ncbi[p[2]] = p[7]
rows = []
for g in E3:
    r = G.loc[g]
    band = r.chrom.replace("chr", "") + r.band
    rows.append({"gene": g, "chrom": r.chrom, "start": int(r.start), "end": int(r.end), "band_ucsc": band, "arm": r.arm,
                 "ncbi_map_location": ncbi.get(g, ""), "agree": ncbi.get(g, "") == band})
t = pd.DataFrame(rows)
t.to_csv(f"{HERE}/results/e3_loci.tsv", sep="\t", index=False)
# UCSC hg38 bands of chromosome 3, for the chromosome drawing in Fig. 1A
cy = pd.read_csv(DATA / "degraders-on-3p" / "dl" / "ucsc" / "cytoBand.txt.gz", sep="\t", header=None,
                 names=["chrom", "s", "e", "band", "stain"])
cy[cy.chrom == "chr3"].to_csv(f"{HERE}/results/cytoband_chr3.tsv", sep="\t", index=False)
print(t.to_string(index=False))
dist = (G.loc["VHL"].start - G.loc["CRBN"].end) / 1e6
nums = {"n_e3_receptors": len(E3), "n_on_3p": int((t.arm == "3p").sum()), "crbn_vhl_distance_mb": round(float(dist), 1),
        "crbn_start_mb": round(G.loc["CRBN"].start / 1e6, 2), "vhl_start_mb": round(G.loc["VHL"].start / 1e6, 2),
        "dcaf1_start_mb": round(G.loc["DCAF1"].start / 1e6, 2), "all_agree_with_ncbi": bool(t.agree.all())}
json.dump(nums, open(f"{HERE}/results/numbers_loci.json", "w"), indent=1)
print(nums)
