"""Shared paths, identifiers, and helpers for analysis/znf675-carnosinase."""
import gzip
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "znf675-carnosinase"
DL = DATA / SLUG / "dl"          # downloads and links made by fetch_data.sh
OT = DL / "opentargets_26.12"    # Open Targets Platform 26.12 parquet outputs
GWC = DL / "gwascat"             # GWAS Catalog harmonised windows
GTEX = DL / "gtex_api"           # GTEx v8 single-variant eQTL responses
RES = HERE / "results"           # small result tables
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

CNDP1_ENSG = "ENSG00000150656"
ZNF675_ENSG = "ENSG00000197372"
ZNF681_ENSG = "ENSG00000196172"
RS8102710 = "19_23687308_G_T"    # T raises ZNF675 and lowers plasma CNDP1 (GRCh38)
RS4932922 = "19_23762333_G_A"    # second ZNF675 eQTL allele, A lowers ZNF675
CNDP1_HG38 = (74534500, 74587212)   # MANE Select gene span on chr18 (plus strand)
ZNF675_LOCUS = (23600000, 23800000)  # chr19 window that holds both ZNF675 alleles

# GWAS Catalog accessions (harmonised files read by fetch_data.sh)
GC = {
    "cndp1_plasma": "GCST90468796",   # Olink, UK Biobank Pharma Proteomics Project (Loya et al. 2025)
    "carnosine": "GCST90264901",      # urine, German Chronic Kidney Disease study (Schlosser et al. 2023)
    "homocarnosine": "GCST90265347",
    "n_acetylcarnosine": "GCST90265558",
    "cndp1_csf": "GCST90944972",      # cerebrospinal fluid, SomaScan (Western et al. 2026)
}


def write_tsv(df, path):
    """Write a table sorted as given, floats at 6 significant digits, no index."""
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False, lineterminator="\n", float_format="%.6g")
    try:
        shown = path.relative_to(REPO)
    except ValueError:
        shown = path
    print(f"wrote {shown} ({len(df)} rows)", flush=True)


def norm_p(z):
    """Two-sided normal P value for a z statistic."""
    return math.erfc(abs(z) / math.sqrt(2))


def read_window(acc, which):
    """A GWAS Catalog window written by fetch_data.sh ('cis' or 'trans'), as a DataFrame."""
    import pandas as pd
    path = GWC / f"{acc}_{which}.tsv.gz"
    with gzip.open(path, "rt") as f:
        df = pd.read_csv(f, sep="\t", dtype={"chromosome": str, "effect_allele": str, "other_allele": str})
    if df.empty:
        raise RuntimeError(f"no rows in {path}")
    for c in ("beta", "standard_error", "effect_allele_frequency", "p_value"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def lookup(df, variant):
    """Beta, SE, P, and effect-allele frequency for ALT of a GRCh38 'chr_pos_ref_alt' id, aligned to ALT.
    Returns None when the variant is absent."""
    ch, pos, ref, alt = variant.split("_")
    r = df[(df.chromosome == ch) & (df.base_pair_location == int(pos))]
    for _, x in r.iterrows():
        if x.effect_allele == alt and x.other_allele == ref:
            return dict(beta=x.beta, se=x.standard_error, p=x.p_value, eaf=x.effect_allele_frequency, n=x.get("n"),
                        rsid=x.get("rsid"))
        if x.effect_allele == ref and x.other_allele == alt:
            return dict(beta=-x.beta, se=x.standard_error, p=x.p_value, eaf=1 - x.effect_allele_frequency, n=x.get("n"),
                        rsid=x.get("rsid"))
    return None


def gtex(name):
    """One GTEx v8 single-variant eQTL response (NES is per alternative allele)."""
    d = json.loads((GTEX / name).read_text())
    for k in ("nes", "error", "pValue"):
        if d.get(k) is None:
            raise RuntimeError(f"{name}: missing {k}")
    return d
