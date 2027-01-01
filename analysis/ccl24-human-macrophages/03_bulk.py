"""Bulk RNA-seq: CCL24 in adult liver and heart of humans and mice (Cardoso-Moreira et al. 2019).

Adult samples: human young adult, older middle age, and senior; mouse P63 (the oldest stage sampled). Writes
results/bulk_ccl24_samples.tsv (one row per sample) and results/bulk_ccl24_summary.tsv (median, minimum, maximum, and n
per species and organ). Values are the authors' RPKM.
"""
import pandas as pd

from common import IN, RES, log

GENE = {"human": ("Human", "ENSG00000106178"), "mouse": ("Mouse", "ENSMUSG00000004814")}  # CCL24 one-to-one orthologs


def adult(sp, stage):
    return stage in {"youngAdult", "olderMidAge", "senior"} if sp == "human" else stage == "P63"


rows = []
for sp, (fn, gid) in GENE.items():
    df = pd.read_csv(IN / "cm2019" / f"{fn}.RPKM.txt", sep=" ", index_col=0)
    df.columns = [c.strip('"') for c in df.columns]
    df.index = [str(i).strip('"') for i in df.index]
    if gid not in df.index:
        raise SystemExit(f"{sp}: {gid} missing")
    for organ in ("Liver", "Heart"):
        for c in df.columns:
            if c.startswith(organ + ".") and adult(sp, c[len(organ) + 1:].rsplit(".", 1)[0]):
                rows.append(dict(species=sp, organ=organ.lower(), sample=c, rpkm=float(df.at[gid, c])))
s = pd.DataFrame(rows).sort_values(["organ", "species", "sample"]).reset_index(drop=True)
s.to_csv(RES / "bulk_ccl24_samples.tsv", sep="\t", index=False, float_format="%.6g")
summ = s.groupby(["organ", "species"]).rpkm.agg(["median", "min", "max", "size"]).reset_index()
summ.columns = ["organ", "species", "median", "min", "max", "n"]
summ.to_csv(RES / "bulk_ccl24_summary.tsv", sep="\t", index=False, float_format="%.6g")
log(summ.to_string())
