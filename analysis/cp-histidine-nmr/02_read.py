"""Rows of the other four histidine studies at the UK Biobank leads and the named variants.

Estonian Biobank and the cross-platform meta-analysis are read in full (no tabix index); the 33-cohort NMR
meta-analysis and CLSA come from the remote-tabix rows of fetch_data.sh. The cross-platform file reports P values
only, so its effects are unsigned.

Writes results/rows.tsv (study, chr, pos, effect allele, other allele, beta, se, eaf, -log10 P) for every study,
including the UK Biobank leads and named variants.
"""
import gzip

import numpy as np
import pandas as pd

from common import GWAS, RES, ROWS, STUDIES

COLS = {
    "estbb": dict(chr="chromosome", pos="base_pair_location", ea="effect_allele", oa="other_allele", beta="beta",
                  se="standard_error", eaf="effect_allele_frequency", mlogp="neg_log_10_p_value"),
    "karjalainen": dict(chr="chromosome", pos="base_pair_location", ea="effect_allele", oa="other_allele",
                        beta="beta", se="standard_error", eaf="effect_allele_frequency", p="p_value"),
    "lotta": dict(chr="hm_chrom", pos="hm_pos", ea="hm_effect_allele", oa="hm_other_allele", p="p_value"),
    "clsa": dict(chr="chromosome", pos="base_pair_location", ea="effect_allele", oa="other_allele", beta="beta",
                 se="standard_error", eaf="effect_allele_frequency", p="p_value"),
}
OUT = ["study", "chr", "pos", "ea", "oa", "beta", "se", "eaf", "mlogp"]


def standardize(c, cols):
    c = c.rename(columns={v: k for k, v in cols.items()})
    c = c.dropna(subset=["chr", "pos"]).copy()
    c["pos"] = c.pos.astype(np.int64)
    c["chr"] = c.chr.astype(str).str.replace("^chr", "", regex=True)
    if "p" in c:
        c["mlogp"] = -np.log10(c.p.clip(lower=1e-300))
    return c


regions = pd.read_csv(RES / "regions.txt", sep="\t", header=None, names=["chr", "pos", "end"], dtype={"chr": str})
want = regions[["chr", "pos"]]
parts = []
for key, cols in COLS.items():
    if STUDIES[key]["file"] == "rows":
        path = ROWS / f"{STUDIES[key]['acc']}.tsv"
        d = pd.read_csv(path, sep="\t", usecols=list(cols.values()), dtype={cols["chr"]: str}, na_values=["NA", ""])
        got, n_rows = standardize(d, cols).merge(want, on=["chr", "pos"]), len(d)
    else:
        path = GWAS / STUDIES[key]["file"]
        with gzip.open(path, "rt") as fh:
            header = fh.readline().rstrip("\n").split("\t")
        missing = [c for c in cols.values() if c not in header]
        if missing:
            raise SystemExit(f"{path}: missing columns {missing}")
        got, n_rows = [], 0
        for c in pd.read_csv(path, sep="\t", usecols=list(cols.values()), chunksize=2_000_000,
                             dtype={cols["chr"]: str, cols["ea"]: str, cols["oa"]: str}, na_values=["NA", ""]):
            n_rows += len(c)
            got.append(standardize(c, cols).merge(want, on=["chr", "pos"]))
        got = pd.concat(got)
    print(f"{key}: {n_rows:,} rows read, {len(got)} at {len(want)} positions", flush=True)
    if got.empty:
        raise SystemExit(f"{key}: no rows at the wanted positions")
    parts.append(got.assign(study=key).reindex(columns=OUT))

ukb = pd.concat([pd.read_csv(RES / "ukb_leads.tsv", sep="\t", dtype={"chr": str}),
                 pd.read_csv(RES / "ukb_named.tsv", sep="\t", dtype={"chr": str})])
parts.append(ukb.assign(study="ukb").reindex(columns=OUT))
rows = pd.concat(parts, ignore_index=True).drop_duplicates(subset=["study", "chr", "pos", "ea", "oa"])
rows["key"] = rows.chr.map(lambda x: int(x) if x.isdigit() else 100)
rows = rows.sort_values(["study", "key", "pos", "ea", "oa"]).drop(columns="key")
rows.to_csv(RES / "rows.tsv", sep="\t", index=False)
print("rows written:", len(rows))
