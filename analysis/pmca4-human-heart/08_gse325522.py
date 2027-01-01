"""PMCA4 share in bulk heart RNA of five non-human species from one study (GEO GSE325522; raw counts of many organs of
cynomolgus macaque, dog, pig, mouse, and rat, processed together).

Streams the long-format count table (sample, species, tissue, Ensembl gene, raw count) and keeps the rows of ATP2B1,
ATP2B4, MYH6, and MYH7. Share per heart sample = ATP2B4 / (ATP2B4 + ATP2B1) raw counts; median per species.
Writes results/gse325522_heart.tsv (per sample) and results/gse325522_summary.tsv.
"""
import gzip

import pandas as pd

from common import D, RES

IDS = {  # Ensembl gene IDs per species (macaque ENSMFAG, dog ENSCAFG, pig ENSSSCG, mouse ENSMUSG, rat ENSRNOG); the
    # one-to-one orthologs of human ATP2B4 and ATP2B1 in DL/ensembl/homology_*.json
    "ATP2B4": ["ENSMUSG00000026463", "ENSRNOG00000003031", "ENSMFAG00000010073", "ENSCAFG00845019471",
               "ENSSSCG00000015273"],
    "ATP2B1": ["ENSMUSG00000019943", "ENSRNOG00000004026", "ENSMFAG00000045257", "ENSCAFG00845019043",
               "ENSSSCG00000027898"],
    "MYH7": ["ENSMUSG00000053093", "ENSRNOG00000016983", "ENSMFAG00000000163"],
    "MYH6": ["ENSMUSG00000040752", "ENSRNOG00000025757", "ENSMFAG00000000323"],
}
id2g = {i: g for g, ids in IDS.items() for i in ids}
keep = []
with gzip.open(D / "gse325522" / "GSE325522_zoomap_rcnt_all_samples1.csv.gz", "rt") as fh:
    hdr = fh.readline().strip().split(",")
    if hdr != ["sid", "species", "tnm", "egid", "rcnt"]:
        raise SystemExit(f"unexpected header {hdr}")
    for line in fh:
        sid, sp, tnm, egid, rc = line.rstrip("\n").split(",")
        if egid in id2g and tnm == "Heart":
            keep.append((sid, sp, tnm, id2g[egid], float(rc)))
K = pd.DataFrame(keep, columns=["sid", "species", "tissue", "gene", "count"])
if K.empty:
    raise SystemExit("no heart rows kept")
W = K.groupby(["species", "tissue", "sid", "gene"])["count"].sum().unstack("gene").reset_index()
W["share"] = W["ATP2B4"] / (W["ATP2B4"] + W["ATP2B1"])
W["myh7_share"] = W["MYH7"] / (W["MYH7"] + W["MYH6"]) if "MYH7" in W else float("nan")
W = W.sort_values(["species", "sid"])
W.to_csv(RES / "gse325522_heart.tsv", sep="\t", index=False, float_format="%.6g")
if W["share"].isna().any():
    raise SystemExit(f"heart samples without ATP2B1 or ATP2B4 counts: {sorted(W[W.share.isna()].sid)}")
S = (W.groupby("species").agg(n=("sid", "size"), median=("share", "median"), min=("share", "min"),
                              max=("share", "max"), myh7_median=("myh7_share", "median")).reset_index())
S.to_csv(RES / "gse325522_summary.tsv", sep="\t", index=False, float_format="%.6g")
print(S.round(3).to_string(index=False))
