"""Bulk RNA-seq: CFD in adult heart and kidney of humans, macaques, mice, and rats (Cardoso-Moreira et al. 2019).

Adult samples: human young adult, older middle age, and senior; macaque 3 years or older (P1095 and later); mouse P63;
rat P112 (the oldest stage sampled in each rodent). Writes results/bulk_cfd_samples.tsv (one row per sample) and
results/bulk_cfd_summary.tsv (median, minimum, maximum, and n per species and organ). Values are the authors' RPKM.
"""
import pandas as pd

from common import IN, RES, log

GENE = {"human": ("Human", "ENSG00000197766"), "macaque": ("Rhesus", "ENSMMUG00000028947"),
        "mouse": ("Mouse", "ENSMUSG00000061780"), "rat": ("Rat", "ENSRNOG00000033564")}  # CFD one-to-one orthologs


def adult(sp, stage):
    if sp == "human":
        return stage in {"youngAdult", "olderMidAge", "senior"}
    if sp == "macaque":
        return stage.startswith("P") and int(stage[1:]) >= 1095
    if sp == "mouse":
        return stage == "P63"
    return stage == "P112"


rows = []
for sp, (fn, gid) in GENE.items():
    df = pd.read_csv(IN / "cm2019" / f"{fn}.RPKM.txt", sep=" ", index_col=0)
    df.columns = [c.strip('"') for c in df.columns]
    df.index = [str(i).strip('"') for i in df.index]
    if gid not in df.index:
        raise SystemExit(f"{sp}: {gid} missing")
    for organ in ("Heart", "Kidney"):
        for c in df.columns:
            if not c.startswith(organ + "."):
                continue
            stage = c[len(organ) + 1:].rsplit(".", 1)[0]
            if adult(sp, stage):
                rows.append(dict(species=sp, organ=organ.lower(), sample=c, stage=stage, rpkm=float(df.at[gid, c])))
s = pd.DataFrame(rows).sort_values(["organ", "species", "sample"]).reset_index(drop=True)
s.to_csv(RES / "bulk_cfd_samples.tsv", sep="\t", index=False, float_format="%.6g")
summ = s.groupby(["organ", "species"]).rpkm.agg(["median", "min", "max", "size"]).reset_index()
summ.columns = ["organ", "species", "median", "min", "max", "n"]
summ.to_csv(RES / "bulk_cfd_summary.tsv", sep="\t", index=False, float_format="%.6g")
log(summ.to_string())
