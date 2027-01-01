"""PMCA4 share in isolated adult human ventricular cells and in chamber tissue (GEO GSE204885; poly(A) RNA-seq,
RSEM gene estimates, so intronic reads are not counted).

Share = ATP2B4 / (ATP2B4 + ATP2B1) on RSEM expected counts per library (share_tpm: the same on TPM, which is
scaled for transcript length). Purity markers (TPM): TNNT2 (cardiomyocytes),
DCN (fibroblasts), PECAM1 (endothelium), MYH11 (smooth muscle); MYH7 / (MYH6 + MYH7) on expected counts.
Writes results/gse204885_libraries.tsv and results/gse204885_summary.tsv.
"""
import gzip
import os
import statistics as st

import pandas as pd

from common import D, RES

G = {"ENSG00000070961": "ATP2B1", "ENSG00000058668": "ATP2B4", "ENSG00000197616": "MYH6", "ENSG00000092054": "MYH7",
     "ENSG00000118194": "TNNT2", "ENSG00000011465": "DCN", "ENSG00000261371": "PECAM1", "ENSG00000133392": "MYH11"}
GD = D / "gse204885"
meta, cur = {}, None
for line in open(GD / "gsm_meta.txt"):
    if line.startswith("^SAMPLE"):
        cur = line.split("=")[1].strip()
        meta[cur] = {}
    elif line.startswith("!Sample_characteristics_ch1") and cur:
        k, v = line.split("=", 1)[1].strip().split(":", 1)
        meta[cur][k.strip()] = v.strip()
files = sorted(f for f in os.listdir(GD) if f.startswith("GSM") and f.endswith("genes.results.gz"))
if not files:
    raise SystemExit("no RSEM files found")
rows = []
for f in files:
    gsm = f.split("_")[0]
    v = {}
    with gzip.open(GD / f, "rt") as fh:
        next(fh)
        for line in fh:
            p = line.rstrip("\n").split("\t")
            gid = p[0].split(".")[0]
            if gid in G:
                v[G[gid]] = (float(p[4]), float(p[5]))
    missing = set(G.values()) - set(v)
    if missing:
        raise SystemExit(f"{f}: missing {missing}")
    c = {g: x[0] for g, x in v.items()}
    t = {g: x[1] for g, x in v.items()}
    ch = meta[gsm]["chamber"]
    rows.append(dict(gsm=gsm, patient=meta[gsm]["patient"], group=meta[gsm]["tissue"], chamber=ch,
                     chamber_class="ventricle" if ch in ("LV", "RV") else "atrium",
                     share=c["ATP2B4"] / (c["ATP2B4"] + c["ATP2B1"]), ATP2B1_count=c["ATP2B1"], ATP2B4_count=c["ATP2B4"],
                     share_tpm=t["ATP2B4"] / (t["ATP2B4"] + t["ATP2B1"]),
                     myh7_share=c["MYH7"] / (c["MYH7"] + c["MYH6"]), ATP2B1_tpm=t["ATP2B1"], ATP2B4_tpm=t["ATP2B4"],
                     TNNT2_tpm=t["TNNT2"], DCN_tpm=t["DCN"], PECAM1_tpm=t["PECAM1"], MYH11_tpm=t["MYH11"]))
R = pd.DataFrame(rows).sort_values(["group", "chamber", "patient"])
R.to_csv(RES / "gse204885_libraries.tsv", sep="\t", index=False, float_format="%.6g")
keys = ["share", "share_tpm", "myh7_share", "ATP2B1_tpm", "ATP2B4_tpm", "TNNT2_tpm", "DCN_tpm", "PECAM1_tpm", "MYH11_tpm"]
out = []
for (grp, cls), g in R.groupby(["group", "chamber_class"]):
    r = dict(group=grp, chamber_class=cls, n_libraries=len(g), n_donors=g["patient"].nunique())
    for k in keys:
        r[f"{k}_median"], r[f"{k}_min"], r[f"{k}_max"] = st.median(g[k]), g[k].min(), g[k].max()
    out.append(r)
S = pd.DataFrame(out)
S.to_csv(RES / "gse204885_summary.tsv", sep="\t", index=False, float_format="%.6g")
print(S[["group", "chamber_class", "n_libraries", "n_donors", "share_median", "share_min", "share_max",
         "myh7_share_median", "DCN_tpm_median", "PECAM1_tpm_median", "MYH11_tpm_median"]].round(3).to_string(index=False))
