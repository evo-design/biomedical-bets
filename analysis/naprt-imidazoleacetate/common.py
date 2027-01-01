"""Shared helpers for analysis/naprt-imidazoleacetate: paths, named variants, the GWAS Catalog studies used, loading
of harmonized summary-statistic extracts with effects aligned to a chosen allele, and small numeric utilities."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

SLUG = "naprt-imidazoleacetate"
DL = DATA / SLUG / "dl"
RESULTS = HERE / "results"
RESULTS.mkdir(exist_ok=True)

CHROM = "8"
WINDOW = (143_350_000, 143_850_000)      # GRCh38, rs10094377 +-250 kb (approximately)

# Named variants: rsid -> (GRCh38 position, allele effects are aligned to, other allele)
LEAD = "rs10094377"
VARIANTS = {
    "rs10094377": (143601980, "C", "T"),   # lead IAA-R variant in spinal fluid; C raises IAA-R and NAPRT
    "rs2242090": (143606566, "G", "C"),    # PYCR3 p.Lys150Asn (K150N), lead S-1-pyrroline-5-carboxylate variant
    "rs1062391": (143580183, "A", "G"),    # second, conditionally distinct spinal-fluid IAA-R signal
    "rs896955": (143576200, "T", "C"),     # NAPRT intronic variant reported for IAA-R in an earlier CSF study
}

# GWAS Catalog extracts: stem -> (accession, metabolite, sample, label)
STUDIES = {
    "csf_iaar": ("GCST90318022", "IAA-R", "Spinal fluid", "Spinal fluid (Knight ADRC and partners)"),
    "brain_iaar": ("GCST90318522", "IAA-R", "Brain", "Brain (Knight ADRC)"),
    "knighteur_iaar": ("GCST90615636", "IAA-R", "Plasma", "Plasma, Knight ADRC, European ancestry"),
    "knightafr_iaar": ("GCST90607312", "IAA-R", "Plasma", "Plasma, Knight ADRC, African ancestry"),
    "clsa_iaar": ("GCST90199815", "IAA-R", "Plasma", "Plasma, CLSA"),
    "sing_iaar": ("GCST90557837", "IAA-R", "Plasma", "Plasma, Singapore (Asian ancestry)"),
    "gckdp_iaar": ("GCST90264280", "IAA-R", "Plasma", "Plasma, GCKD"),
    "gckdu_iaar": ("GCST90264281", "IAA-R", "Urine", "Urine, GCKD"),
    # Faquih et al. 2026 is a logistic GWAS of whether imidazoleacetate was missing (odds of a missing value), not of
    # its level, although the GWAS Catalog record names the trait as levels. It is kept apart from the level studies.
    "faquih_iaa": ("GCST90840445", "IAA missing", "Blood", "Blood, odds of a missing value (Faquih et al.)"),
    "gckdp_iaa": ("GCST90264645", "IAA", "Plasma", "Plasma, GCKD"),
    "gckdu_iaa": ("GCST90264646", "IAA", "Urine", "Urine, GCKD"),
    "brain_iaa": ("GCST90319135", "IAA", "Brain", "Brain (Knight ADRC)"),
    "csf_m4iaa": ("GCST90317966", "1-methyl-4-IAA", "Spinal fluid", "Spinal fluid"),
    "csf_m5iaa": ("GCST90318062", "1-methyl-5-IAA", "Spinal fluid", "Spinal fluid"),
    "brain_m4iaa": ("GCST90318430", "1-methyl-4-IAA", "Brain", "Brain"),
    "brain_m5iaa": ("GCST90318584", "1-methyl-5-IAA", "Brain", "Brain"),
    "clsa_m4iaa": ("GCST90199717", "1-methyl-4-IAA", "Plasma", "Plasma, CLSA"),
    "clsa_m5iaa": ("GCST90199901", "1-methyl-5-IAA", "Plasma", "Plasma, CLSA"),
    "gckdp_m4iaa": ("GCST90264223", "1-methyl-4-IAA", "Plasma", "Plasma, GCKD"),
    "gckdp_m5iaa": ("GCST90264225", "1-methyl-5-IAA", "Plasma", "Plasma, GCKD"),
    "gckdu_m4iaa": ("GCST90264224", "1-methyl-4-IAA", "Urine", "Urine, GCKD"),
    "gckdu_m5iaa": ("GCST90264226", "1-methyl-5-IAA", "Urine", "Urine, GCKD"),
    "knighteur_m4iaa": ("GCST90615512", "1-methyl-4-IAA", "Plasma", "Plasma, Knight ADRC"),
    "knighteur_m5iaa": ("GCST90615772", "1-methyl-5-IAA", "Plasma", "Plasma, Knight ADRC"),
    "clsa_p5c": ("GCST90200381", "P5C", "Plasma", "Plasma, CLSA"),
    "csf_p5c": ("GCST90318235", "P5C", "Spinal fluid", "Spinal fluid"),
    "ukb_naprt_protein": ("GCST90469999", "NAPRT protein", "Plasma", "UK Biobank, Olink"),
}

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def load_gwas(stem):
    """Read a harmonized extract (header + rows) into chrom, pos, ea, oa, beta, se, eaf, p, rsid, n, z."""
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
    out["n"] = pd.to_numeric(d["n"], errors="coerce") if "n" in d.columns else np.nan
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
    bad = ~(out.p > 0)
    out.loc[bad, "p"] = 2 * stats.norm.sf(out.loc[bad, "z"].abs())
    out = out.drop_duplicates(subset=["pos", "ea", "oa"]).reset_index(drop=True)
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
            "eaf": (r.eaf if s == 1 else 1 - r.eaf) if pd.notna(r.eaf) else np.nan, "rsid": r.rsid, "n": r.n}


def align_sign(ea, oa, ea2, oa2):
    """+1 or -1 to express an effect given for ea2 in terms of ea; 0 if the alleles do not match. Palindromic pairs
    are matched on the forward strand only (both GWAS Catalog harmonized files and eQTLGen report forward-strand
    alleles)."""
    if {ea, oa} in ({"A", "T"}, {"C", "G"}):
        if (ea2, oa2) == (ea, oa):
            return 1
        if (ea2, oa2) == (oa, ea):
            return -1
        return 0
    if (ea2, oa2) == (ea, oa) or (COMP.get(ea2), COMP.get(oa2)) == (ea, oa):
        return 1
    if (ea2, oa2) == (oa, ea) or (COMP.get(ea2), COMP.get(oa2)) == (oa, ea):
        return -1
    return 0


def cond_z(z1, z2, r):
    """Approximate z of variant 1 conditional on variant 2, from marginal z values and their signed LD r."""
    return (z1 - r * z2) / np.sqrt(1 - r * r)


def pearson(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    return float(np.corrcoef(x, y)[0, 1])


def dump(obj, name):
    with open(RESULTS / name, "w") as f:
        json.dump(obj, f, indent=1, sort_keys=True, default=float)
        f.write("\n")


def sig(x, n=3):
    return float(f"{x:.{n}g}")
