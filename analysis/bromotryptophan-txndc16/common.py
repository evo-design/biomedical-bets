"""Shared helpers for the bromotryptophan-txndc16 analysis: paths, variants, windows, and loaders for the GWAS and eQTL
extracts written by fetch_data.sh. Effects are aligned to a chosen allele by the helpers below."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "bromotryptophan-txndc16"
DL = DATA / SLUG / "dl"
RESULTS = HERE / "results"
RESULTS.mkdir(exist_ok=True)

# Variants (GRCh38). Effects are reported per copy of the allele named last (the minor allele in Europeans).
VARIANTS = {
    "rs117463339": dict(chrom="14", pos=52514946, ea="C", oa="G", label="TXNDC16 A180G (lead)"),
    "rs74520652": dict(chrom="14", pos=52634212, ea="C", oa="G", label="ERO1A-side proxy"),
    "rs145600547": dict(chrom="14", pos=52648632, ea="A", oa="ACT", label="ERO1A deletion (urine lead, Sekula 2020)"),
    "rs146532334": dict(chrom="22", pos=36507049, ea="T", oa="C", label="FOXRED2 upstream"),
}
LEAD14, PROXY14, DEL14, LEAD22 = "rs117463339", "rs74520652", "rs145600547", "rs146532334"
WINDOW_FETCH = 500_000      # +-500 kb kept by fetch_data.sh
WINDOW_COLOC = 250_000      # +-250 kb for the primary colocalisation

# 6-bromotryptophan GWAS extracts: stem -> (label, GWAS Catalog accession, n in the GWAS Catalog record)
COHORTS = {
    "clsa": ("CLSA", "GCST90200201", 8214),
    "gckd": ("GCKD", "GCST90264725", 4956),
    "knight": ("Knight ADRC", "GCST90616200", 2392),
}
EQTL_COLS = ["molecular_trait_id", "chromosome", "position", "ref", "alt", "variant", "ma_samples", "maf", "pvalue",
             "beta", "se", "type", "ac", "an", "r2", "molecular_trait_object_id", "gene_id", "median_tpm", "rsid"]

# Colocalisation priors (Giambartolomei et al. 2014 defaults) and Wakefield prior SD
P1, P2, P12, PRIOR_SD = 1e-4, 1e-4, 1e-5, 0.15
# A subset of eight GTEx tissues, summarized separately (eQTL Catalogue dataset ids)
EIGHT = ["QTD000116", "QTD000266", "QTD000271", "QTD000281", "QTD000286", "QTD000316", "QTD000341", "QTD000356"]
BLOOD = "QTD000356"


def load_gwas(stem, chrom):
    """Read a 6-BrTrp GWAS extract into columns pos, ea, oa, beta, se, eaf, p, rsid, z (GWAS-SSF harmonised layout)."""
    path = DL / "gwas" / f"{stem}_chr{chrom}.tsv.gz"
    d = pd.read_csv(path, sep="\t", dtype=str)
    if d.empty:
        raise SystemExit(f"empty extract {path}")
    m = {"base_pair_location": "pos", "effect_allele": "ea", "other_allele": "oa", "beta": "beta",
         "standard_error": "se", "effect_allele_frequency": "eaf", "p_value": "p", "rsid": "rsid"}
    missing = [k for k in m if k not in d.columns]
    if missing:
        raise SystemExit(f"{path}: missing columns {missing}")
    out = d[list(m)].rename(columns=m)
    for c in ("pos", "beta", "se", "eaf", "p"):
        out[c] = pd.to_numeric(out[c], errors="coerce")
    n0 = len(out)
    out = out.dropna(subset=["pos", "beta", "se"])
    out = out[out.se > 0].copy()
    if len(out) < 0.5 * n0:
        print(f"WARNING {path}: {n0 - len(out)} of {n0} rows dropped for missing beta/se", file=sys.stderr)
    out["pos"] = out.pos.astype(int)
    out["ea"] = out.ea.str.upper()
    out["oa"] = out.oa.str.upper()
    out["z"] = out.beta / out.se
    bad = ~(out.p > 0)
    out.loc[bad, "p"] = 2 * stats.norm.sf(out.loc[bad, "z"].abs())
    out["logp"] = -(np.log10(2) + stats.norm.logsf(out.z.abs()) / np.log(10))   # -log10 p from z (no underflow)
    out.index = range(len(out))
    return out


def load_eqtl(dataset, chrom):
    """Read an eQTL Catalogue extract (all genes) for one dataset and window."""
    path = DL / "eqtlcat" / f"{dataset}_chr{chrom}.tsv.gz"
    e = pd.read_csv(path, sep="\t", header=None, names=EQTL_COLS,
                    dtype={"chromosome": str, "ref": str, "alt": str, "rsid": str, "gene_id": str})
    if e.empty:
        raise SystemExit(f"empty eQTL extract {path}")
    for c in ("beta", "se", "pvalue"):
        e[c] = pd.to_numeric(e[c], errors="coerce")
    return e


def at(d, pos, ea, oa):
    """Row of d (columns pos, ea, oa, beta, se, z, eaf, p) at pos for the pair (ea, oa), aligned to ea; None if absent."""
    m = d[(d.pos == pos) & (((d.ea == ea) & (d.oa == oa)) | ((d.ea == oa) & (d.oa == ea)))]
    if len(m) == 0:
        return None
    if len(m) > 1:
        raise SystemExit(f"duplicate rows at {pos} {ea}/{oa}")
    r = m.iloc[0]
    s = 1 if r.ea == ea else -1
    return {"beta": s * r.beta, "se": r.se, "z": s * r.z, "p": r.p,
            "eaf": (r.eaf if s == 1 else 1 - r.eaf) if pd.notna(r.eaf) else np.nan, "rsid": r.rsid}


def read_json(path):
    with open(path) as f:
        return json.load(f)


def dump(obj, name):
    """Write a JSON file to results/ with sorted keys."""
    with open(RESULTS / name, "w") as f:
        json.dump(obj, f, indent=1, sort_keys=True, default=float)
        f.write("\n")


def gene_names():
    """Ensembl gene id -> symbol for every gene in the eQTL extracts (Ensembl REST lookup); the id if retired."""
    return {k: (v["symbol"] if v and v.get("symbol") else k)
            for k, v in read_json(DL / "ensembl" / "gene_lookup.json").items()}
