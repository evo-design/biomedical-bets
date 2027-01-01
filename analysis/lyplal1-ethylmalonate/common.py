"""Shared helpers for the lyplal1-ethylmalonate analysis: paths, the index variant, and loading of GWAS Catalog
harmonised summary-statistics extracts with effects aligned to a chosen allele."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

SLUG = "lyplal1-ethylmalonate"
DL = DATA / SLUG / "dl"
RESULTS = HERE / "results"
RESULTS.mkdir(exist_ok=True)

# Index variant: rs12080335, GRCh38 chr1:219,286,645 T>C. Effects are reported per copy of the C allele.
CHROM, POS, EA, OA = "1", 219286645, "C", "T"
WINDOW = (218986645, 219586645)   # +-300 kb
GWS = 1e-8                        # threshold used to define the association block

# Metabolite GWAS extracts (file stem -> label). CLSA: Chen et al. 2023; GCKD: Schlosser et al. 2023;
# CSF: Wang et al. 2024 (Knight ADRC and six other cohorts); Knight ADRC plasma: Yang et al. 2025.
ETHYLMALONATE = {
    "clsa_ethylmalonate": "CLSA plasma",
    "gckd_urine_ethylmalonate": "GCKD urine",
    "knight_plasma_ethylmalonate": "Knight ADRC plasma",
    "gckd_plasma_ethylmalonate": "GCKD plasma",
    "knight_csf_ethylmalonate": "CSF, pooled cohorts",
}
CONTROLS = {
    "clsa_butyrylcarnitine": "butyrylcarnitine",
    "clsa_butyrylglycine": "butyrylglycine",
    "clsa_methylsuccinate": "methylsuccinate",
    "clsa_isobutyrylcarnitine": "isobutyrylcarnitine",
}
ACCESSION = {
    "clsa_ethylmalonate": "GCST90200705", "clsa_butyrylcarnitine": "GCST90200673", "clsa_butyrylglycine": "GCST90199706",
    "clsa_methylsuccinate": "GCST90200352", "clsa_isobutyrylcarnitine": "GCST90199698",
    "gckd_urine_ethylmalonate": "GCST90265098", "gckd_plasma_ethylmalonate": "GCST90265097",
    "knight_plasma_ethylmalonate": "GCST90616431", "knight_csf_ethylmalonate": "GCST90318214",
    "pqtl_ages": "GCST90086976", "pqtl_interval": "GCST90241842", "pqtl_knight_csf": "GCST90421707",
    "pqtl_knight_plasma": "GCST90617552", "pqtl_aask": "GCST90233452",
}
# LYPLAL1 protein QTL extracts (SomaScan): file stem -> label
PQTL = {
    "pqtl_ages": "AGES serum",
    "pqtl_interval": "INTERVAL plasma",
    "pqtl_knight_csf": "CSF, pooled cohorts",
    "pqtl_knight_plasma": "Knight ADRC plasma",
    "pqtl_aask": "AASK serum",
}
# Current (GENCODE v44 / HGNC) names. The GTEx v8 portal calls ENSG00000228063 "LYPLAL1-AS1" (GENCODE v26 name).
GENES = {"ENSG00000143353": "LYPLAL1", "ENSG00000228063": "LYPLAL1-DT", "ENSG00000228536": "LYPLAL1-AS1"}


def load_gwas(stem):
    """Read a harmonised extract (header line + rows) into columns chrom, pos, ea, oa, beta, se, eaf, p, rsid, z.

    Handles both GWAS Catalog layouts: GWAS-SSF (chromosome, base_pair_location, ...) and the older harmonised layout
    (hm_chrom, hm_pos, hm_effect_allele, hm_other_allele, hm_beta, ...)."""
    path = DL / "gwas" / f"{stem}.tsv"
    d = pd.read_csv(path, sep="\t", dtype=str)
    if d.empty:
        raise SystemExit(f"empty extract {path}")
    if "hm_pos" in d.columns:
        m = {"hm_chrom": "chrom", "hm_pos": "pos", "hm_effect_allele": "ea", "hm_other_allele": "oa", "hm_beta": "beta",
             "standard_error": "se", "hm_effect_allele_frequency": "eaf", "p_value": "p", "hm_rsid": "rsid"}
    else:
        m = {"chromosome": "chrom", "base_pair_location": "pos", "effect_allele": "ea", "other_allele": "oa",
             "beta": "beta", "standard_error": "se", "effect_allele_frequency": "eaf", "p_value": "p", "rsid": "rsid"}
    missing = [k for k in m if k not in d.columns]
    if missing:
        raise SystemExit(f"{path}: missing columns {missing}")
    out = d[list(m)].rename(columns=m)
    if "n" in d.columns:
        out["n"] = pd.to_numeric(d["n"], errors="coerce")
    for c in ("pos", "beta", "se", "eaf", "p"):
        out[c] = pd.to_numeric(out[c], errors="coerce")
    n0 = len(out)
    out = out.dropna(subset=["pos", "beta", "se"]).copy()
    out = out[out.se > 0]
    if len(out) < 0.5 * n0:
        print(f"WARNING {stem}: {n0 - len(out)} of {n0} rows dropped for missing beta/se", file=sys.stderr)
    out["pos"] = out.pos.astype(int)
    out["ea"] = out.ea.str.upper()
    out["oa"] = out.oa.str.upper()
    out["z"] = out.beta / out.se
    # p values of 0 or missing (beyond double precision) are recomputed from z
    bad = ~(out.p > 0)
    out.loc[bad, "p"] = 2 * stats.norm.sf(out.loc[bad, "z"].abs())
    out.index = range(len(out))
    return out


def at(d, pos, ea, oa):
    """Row of d at pos for the biallelic pair (ea, oa), with beta, z and eaf aligned to ea. None if absent."""
    m = d[(d.pos == pos) & (((d.ea == ea) & (d.oa == oa)) | ((d.ea == oa) & (d.oa == ea)))]
    if len(m) == 0:
        return None
    if len(m) > 1:
        raise SystemExit(f"duplicate rows at {pos} {ea}/{oa}")
    r = m.iloc[0]
    s = 1 if r.ea == ea else -1
    return {"beta": s * r.beta, "se": r.se, "z": s * r.z, "p": r.p,
            "eaf": (r.eaf if s == 1 else 1 - r.eaf) if pd.notna(r.eaf) else np.nan, "rsid": r.rsid,
            "n": (r.n if "n" in r.index else np.nan)}


def dump(obj, name):
    """Write a JSON file to results/ with sorted keys (floats as they are)."""
    with open(RESULTS / name, "w") as f:
        json.dump(obj, f, indent=1, sort_keys=True, default=float)
        f.write("\n")


def pfmt(p):
    """p value as a short string (two significant figures)."""
    return f"{p:.2g}"
