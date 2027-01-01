"""Shared helpers for analysis/nt5c-orotidine: paths, named variants, the GWAS Catalog studies used, loading of
harmonized summary-statistic extracts with effects aligned to a chosen allele, and small numeric utilities."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

SLUG = "nt5c-orotidine"
DL = DATA / SLUG / "dl"
RESULTS = HERE / "results"
RESULTS.mkdir(exist_ok=True)

CHROM = "17"
WINDOW = (74_850_000, 75_550_000)       # GRCh38; NT5C P68L at 75,131,253 and the second NT5C protein signal

# Named variants: rsid -> (GRCh38 chromosome, position, allele effects are aligned to, other allele)
LEAD = "rs11541956"
VARIANTS = {
    "rs11541956": ("17", 75131253, "A", "G"),   # NT5C p.Pro68Leu (P68L); A = Leu
    "rs78625720": ("17", 75144846, "A", "G"),   # perfect European proxy of P68L; lead of the Olink NT5C signal
    "rs78952063": ("17", 75509917, "A", "G"),   # second Olink NT5C protein signal (CASKIN2 intron)
    "rs4316067": ("7", 33041902, None, None),   # NT5C3A; lead orotate variant (alleles read from the files)
}

# GWAS Catalog extracts: stem -> (accession, molecule, sample, label)
STUDIES = {
    "clsa_otd": ("GCST90200681", "orotidine", "Plasma", "Plasma, CLSA"),
    "knighteur_otd": ("GCST90615574", "orotidine", "Plasma", "Plasma, Knight ADRC"),
    "csf_otd": ("GCST90317996", "orotidine", "Spinal fluid", "Spinal fluid"),
    "brain_otd": ("GCST90318471", "orotidine", "Brain", "Brain"),
    "gckdp_otd": ("GCST90265761", "orotidine", "Plasma", "Plasma, GCKD"),
    "gckdu_otd": ("GCST90265762", "orotidine", "Urine", "Urine, GCKD"),
    "clsa_ota": ("GCST90200392", "orotate", "Plasma", "Plasma, CLSA"),
    "knighteur_ota": ("GCST90616479", "orotate", "Plasma", "Plasma, Knight ADRC"),
    "csf_ota": ("GCST90318248", "orotate", "Spinal fluid", "Spinal fluid"),
    "brain_ota": ("GCST90318976", "orotate", "Brain", "Brain"),
    "gckdp_ota": ("GCST90265759", "orotate", "Plasma", "Plasma, GCKD"),
    "gckdu_ota": ("GCST90265760", "orotate", "Urine", "Urine, GCKD"),
    "clsa_dho": ("GCST90200444", "dihydroorotate", "Plasma", "Plasma, CLSA"),
    "knighteur_dho": ("GCST90616528", "dihydroorotate", "Plasma", "Plasma, Knight ADRC"),
    "gckdp_dho": ("GCST90265038", "dihydroorotate", "Plasma", "Plasma, GCKD"),
    "gckdu_dho": ("GCST90265039", "dihydroorotate", "Urine", "Urine, GCKD"),
    "clsa_urd": ("GCST90200407", "uridine", "Plasma", "Plasma, CLSA"),
    "clsa_dur": ("GCST90200413", "2'-deoxyuridine", "Plasma", "Plasma, CLSA"),
    "clsa_m5u": ("GCST90199783", "5-methyluridine", "Plasma", "Plasma, CLSA"),
    "gckdp_dur": ("GCST90264435", "2'-deoxyuridine", "Plasma", "Plasma, GCKD"),
    "gckdp_urd": ("GCST90266122", "uridine", "Plasma", "Plasma, GCKD"),
    "gckdu_urd": ("GCST90266123", "uridine", "Urine", "Urine, GCKD"),
    "olink_nt5c": ("GCST90470092", "NT5C protein", "Plasma", "UK Biobank, Olink"),
    "yang_nt5c": ("GCST90617641", "NT5C protein", "Plasma", "Knight ADRC, SomaScan"),
    "western_nt5c": ("GCST90421796", "NT5C protein", "Spinal fluid", "Spinal fluid, SomaScan (eight cohorts)"),
}
OROT = [s for s in STUDIES if s.endswith("_otd") or s.endswith("_ota")]

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def load_gwas(stem, sub="gwas"):
    """Read a harmonized extract (header + rows) into chrom, pos, ea, oa, beta, se, eaf, p, rsid, n, z."""
    path = DL / sub / f"{stem}.tsv"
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
