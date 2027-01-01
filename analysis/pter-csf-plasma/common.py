"""Shared helpers for analysis/pter-csf-plasma: study list, loaders for GWAS Catalog harmonised region files and the
1000 Genomes phased panel, and marker definitions. Positions are GRCh38 (chromosome 10)."""
import math
import sys
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "pter-csf-plasma"
DL = DATA / SLUG
GWAS = DL / "gwas"
KG = DL / "1kg"
API = DL / "api"
WORK = DL / "work"
RES = HERE / "results"
REGION = ("10", 16300000, 16600000)

# label -> (GCST accession, fluid or tissue, metabolite, cohort, nominal N used when the file has no n column)
STUDIES = {
    "CSF_NABA": ("GCST90318040", "CSF", "NABA", "CSF meta-analysis (6 cohorts in 2 datasets)", 2570),
    "CSF_NAT": ("GCST90318094", "CSF", "NAT", "CSF meta-analysis (6 cohorts in 2 datasets)", 2566),
    "CSF_NAAla": ("GCST90318175", "CSF", "NAAla", "CSF meta-analysis (6 cohorts in 2 datasets)", 2570),
    "cortex_NABA": ("GCST90318548", "brain", "NABA", "brain meta-analysis (3 cohorts)", 989),
    "cortex_NAT": ("GCST90318637", "brain", "NAT", "brain meta-analysis (3 cohorts)", 989),
    "cortex_NAAla": ("GCST90318846", "brain", "NAAla", "brain meta-analysis (3 cohorts)", 1004),
    "Wisc_NABA": ("GCST90026206", "CSF", "NABA", "Wisconsin CSF", 291),
    "CLSA_NABA": ("GCST90199866", "plasma", "NABA", "CLSA", 8231),
    "CLSA_NAT": ("GCST90199967", "plasma", "NAT", "CLSA", 8160),
    "CLSA_NAAla": ("GCST90200303", "plasma", "NAAla", "CLSA", 8220),
    "GCKDp_NABA": ("GCST90265538", "plasma", "NABA", "GCKD", 4948),
    "GCKDu_NABA": ("GCST90265539", "urine", "NABA", "GCKD", 4870),
    "GCKDp_NAT": ("GCST90265600", "plasma", "NAT", "GCKD", 4922),
    "GCKDu_NAT": ("GCST90265601", "urine", "NAT", "GCKD", 4912),
    "Knight_NABA": ("GCST90615705", "plasma", "NABA", "Knight ADRC (European ancestry)", 1906),
    "Knight_NAT": ("GCST90615874", "plasma", "NAT", "Knight ADRC (European ancestry)", 1906),
    "Dutch_6.57_166.02": ("GCST90291861", "CSF", "NAT-mass feature", "Dutch CSF", 965),
    "Dutch_2.92_130.05": ("GCST90291434", "CSF", "NABA-mass feature", "Dutch CSF", 965),
    "Dutch_3.00_130.05": ("GCST90291622", "CSF", "NABA-mass feature", "Dutch CSF", 965),
    "Dutch_3.04_132.06": ("GCST90291582", "CSF", "NABA-mass feature", "Dutch CSF", 965),
    "Dutch_NAAla": ("GCST90291101", "CSF", "NAAla", "Dutch CSF", 965),
}

# Markers (position, reference allele, effect allele as named on the page), GRCh38 forward strand.
#   A  rs12572781-A, the tag named in the title
#   B  rs10795395-G, which marks the common background of A (palindromic G/C)
#   C  rs28876746-A, which marks the rarer background of A
#   D  rs1055338-C, the second, independent signal near the 3' end of PTER
MARK = {"A": (16441082, "G", "A"), "B": (16440482, "C", "G"), "C": (16452668, "C", "A"), "D": (16513465, "T", "C")}
RSID = {"A": "rs12572781", "B": "rs10795395", "C": "rs28876746", "D": "rs1055338"}
PAL = ({"A", "T"}, {"C", "G"})


def _f(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def region_file(label):
    return GWAS / f"{STUDIES[label][0]}.region.tsv"


# GWAS Catalog harmonisation codes for rows whose alleles (and beta) were swapped relative to the submitted file. The
# METAL Direction column is not swapped, so it stays oriented to the submitted effect allele on these rows.
HM_FLIPPED = {"2", "4", "6", "8", "11", "13"}


def _half_unit(s):
    """Half of the last printed decimal place of a number written as text (e.g. "0.0029" -> 0.00005)."""
    s = s.strip().lower()
    mant, _, exp = s.partition("e")
    d = len(mant.split(".")[1]) if "." in mant else 0
    return 0.5 * 10.0 ** (-(d - (int(exp) if exp else 0)))


def load(label):
    """dict pos -> list of rows {ea, oa, beta, se, eaf, p, n}; harmonised columns where the file has them."""
    gcst, _, _, _, n_nom = STUDIES[label]
    path = region_file(label)
    if not path.exists():
        raise FileNotFoundError(f"{label}: {path} (run fetch_data.sh)")
    out, nrow = {}, 0
    with open(path) as fh:
        hd = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hd)}
        hm = "hm_pos" in ix
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(hd):
                continue
            if hm:
                pos, ea, oa = _f(f[ix["hm_pos"]]), f[ix["hm_effect_allele"]], f[ix["hm_other_allele"]]
                beta, eaf = _f(f[ix["hm_beta"]]), _f(f[ix["hm_effect_allele_frequency"]])
            else:
                pos, ea, oa = _f(f[ix["base_pair_location"]]), f[ix["effect_allele"]], f[ix["other_allele"]]
                beta, eaf = _f(f[ix["beta"]]), _f(f[ix["effect_allele_frequency"]])
            se, p = _f(f[ix["standard_error"]]), _f(f[ix["p_value"]])
            n = _f(f[ix["n"]]) if "n" in ix else None
            if pos is None or beta is None:
                continue
            if se is None and p is not None and 0 < p < 1 and beta != 0:
                se = abs(beta) / stats.norm.isf(p / 2)
            # Some files round SE to 4 decimals, which near z = 30 moves beta / SE by up to about 2%, while their P
            # values keep three or more significant digits. Where P implies |z| >= 2 and |beta| / z(P) lies within the
            # rounding interval of the printed beta and SE (so that P was computed from the same normal z), SE is
            # taken as |beta| / z(P). Files whose P values come from another distribution keep their printed SE.
            elif se is not None and p is not None and 0 < p < 1 and beta != 0 and stats.norm.isf(p / 2) >= 2:
                zp = stats.norm.isf(p / 2)
                hb = _half_unit(f[ix["hm_beta"]] if hm else f[ix["beta"]])
                hs = _half_unit(f[ix["standard_error"]])
                if (abs(beta) - hb) / zp <= se + hs and (abs(beta) + hb) / zp >= se - hs:
                    se = abs(beta) / zp
            if se is None or se <= 0:
                continue
            nrow += 1
            out.setdefault(int(pos), []).append(dict(ea=ea.upper(), oa=oa.upper(), beta=beta, se=se, eaf=eaf, p=p,
                                                     n=n if n else n_nom, direction=f[ix["Direction"]] if "Direction" in ix else "",
                                                     hm_flipped=f[ix["hm_code"]] in HM_FLIPPED if "hm_code" in ix else False))
    if nrow == 0:
        raise RuntimeError(f"{label}: no usable rows in {path}")
    return out


def get(study, pos, ref, alt):
    """Effect of the ALT allele at pos (GRCh38 forward strand), or None if absent."""
    for r in study.get(pos, []):
        if r["ea"] == alt and r["oa"] == ref:
            return dict(r, beta_alt=r["beta"], eaf_alt=r["eaf"], flip=False)
        if r["ea"] == ref and r["oa"] == alt:
            return dict(r, beta_alt=-r["beta"], eaf_alt=(1 - r["eaf"]) if r["eaf"] is not None else None, flip=True)
    return None


def pval(z):
    return float(2 * stats.norm.sf(abs(z)))


def load_1kg(super_pop="EUR"):
    """Phased biallelic SNVs of the unrelated phase-3 samples of one super-population.
    Returns (variants [(pos, ref, alt, id)], H uint8 [n_var, 2 * n_samples], samples)."""
    keep = set()
    with open(KG / "phase3_2504.panel") as fh:
        fh.readline()
        for line in fh:
            s, pop, sp = line.split("\t")[:3]
            if sp == super_pop:
                keep.add(s)
    variants, rows, idx, samples = [], [], None, None
    with open(KG / "region.vcf") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                hd = line.rstrip("\n").split("\t")
                idx = [i for i, s in enumerate(hd) if i >= 9 and s in keep]
                samples = [hd[i] for i in idx]
                continue
            f = line.rstrip("\n").split("\t")
            ref, alt = f[3], f[4]
            if "," in alt or len(ref) != 1 or len(alt) != 1:
                continue
            g, ok = [], True
            for i in idx:
                gt = f[i].split(":")[0]
                if len(gt) != 3 or gt[1] != "|":
                    ok = False
                    break
                g.append(int(gt[0]))
                g.append(int(gt[2]))
            if ok:
                variants.append((int(f[1]), ref, alt, f[2]))
                rows.append(g)
    if not variants or not samples:
        raise RuntimeError("no variants or samples parsed from the 1000 Genomes region")
    return variants, np.array(rows, dtype=np.uint8), samples


def panel():
    """Cached EUR panel: (variants, H). Built by 01_panel.py into data/<slug>/work/."""
    f = WORK / "eur_panel.npz"
    if not f.exists():
        raise FileNotFoundError(f"{f} (run 01_panel.py)")
    z = np.load(f, allow_pickle=False)
    variants = [(int(p), r, a, i) for p, r, a, i in zip(z["pos"], z["ref"], z["alt"], z["vid"])]
    return variants, z["H"]


def dosage(H):
    return H[:, 0::2] + H[:, 1::2]
