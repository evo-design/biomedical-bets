"""Correlation of every extended-MHC SNP with HLA-DR3 (DRB1*03:01) in 1000 Genomes European samples, the reference
used to read DR3 from summary statistics that report SNPs only.

Inputs: 1000 Genomes phase 3 genotypes of chr6:28,477,797-33,448,354 (GRCh37); HLA types (Abi-Rached et al. 2018);
        sample panel.
Output: results/dr3_tags_1000g.tsv.gz  rsid, position (GRCh37), ref, alt, alt allele frequency, Pearson r between
        alt-allele dosage and DR3 dosage (number of DRB1*03:01 alleles, 0-2), for biallelic SNPs with minor allele
        frequency of at least 0.5% in the 503 European samples
        results/dr3_freq.json  DR3 allele frequency
"""
import gzip
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

OWN = DATA / "dr3-lysosomal-proteins"
KG = OWN / "kg"
RES = HERE / "results"
MAF = 0.005

eur = [l.split("\t")[0] for l in open(KG / "integrated_call_samples_v3.20130502.ALL.panel").read().strip().split("\n")[1:]
       if l.split("\t")[2] == "EUR"]
dos = {}
with open(KG / "20181129_HLA_types_full_1000_Genomes_Project_panel.txt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    i1, i2, isid = hdr.index("HLA-DRB1 1"), hdr.index("HLA-DRB1 2"), hdr.index("Sample ID")
    for line in fh:
        t = line.rstrip("\n").split("\t")
        if t[isid] in eur:
            dos[t[isid]] = int(t[i1].strip().lstrip("*").startswith("03:01")) + int(t[i2].strip().lstrip("*").startswith("03:01"))
rows = []
with gzip.open(KG / "chr6_mhc_grch37.vcf.gz", "rt") as fh:
    for line in fh:
        if line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            h = line.rstrip("\n").split("\t")
            idx = [h.index(s) for s in eur if s in h and s in dos]
            y = np.array([dos[h[i]] for i in idx], float)
            continue
        t = line.rstrip("\n").split("\t", 9 + 0)
        if len(t[3]) != 1 or len(t[4]) != 1 or not t[2].startswith("rs"):
            continue
        f = line.rstrip("\n").split("\t")
        g = np.array([(f[i][0] == "1") + (f[i][2] == "1") for i in idx], float)
        af = g.mean() / 2
        if af < MAF or af > 1 - MAF:
            continue
        r = float(np.corrcoef(g, y)[0, 1])
        rows.append((int(t[1]), t[2], t[3], t[4], af, r))
if not rows:
    raise RuntimeError("no SNPs read from the 1000 Genomes extract")
rows.sort()
RES.mkdir(exist_ok=True)
with gzip.GzipFile(RES / "dr3_tags_1000g.tsv.gz", "wb", mtime=0) as gz:
    gz.write(b"rsid\tpos_grch37\tref\talt\talt_af_eur\tr_alt_dr3\n")
    for p, rs, ref, alt, af, r in rows:
        gz.write(f"{rs}\t{p}\t{ref}\t{alt}\t{af:.6f}\t{r:.6f}\n".encode())
freq = float(y.sum() / (2 * len(y)))
json.dump({"n_eur": len(y), "dr3_freq": freq, "n_snps": len(rows)}, open(RES / "dr3_freq.json", "w"), indent=1)
top = sorted(rows, key=lambda x: -abs(x[5]))[:5]
print(f"EUR samples {len(y)}, DR3 allele frequency {freq:.4f}, SNPs {len(rows)}")
for t in top:
    print(t)
