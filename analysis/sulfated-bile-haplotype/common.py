"""Shared settings and loaders for sulfated-bile-haplotype (imported by the numbered scripts).

Positions are GRCh38. Effects are given per copy of the named allele (the G allele of rs11656408 at 17q11.2, and for
comparison the G allele of rs11239528 at MARCHF8 and the A allele of FUT2 rs601338).
"""
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "sulfated-bile-haplotype"
HERE = Path(__file__).resolve().parent
RES = HERE / "results"
DL = DATA / SLUG / "dl"
API = DL / "api"

# Sites: name -> (chromosome, position, effect allele, other allele, rsid)
SITES = {
    "MARCHF8": ("10", 45459588, "G", "A", "rs11239528"),
    "FUT2": ("19", 48703417, "A", "G", "rs601338"),
    "17q11.2": ("17", 30310155, "G", "A", "rs11656408"),
}
OT_VARIANT = "17_30310155_A_G"  # rs11656408 in Open Targets notation (ref A, alt G)
GTEX_VARIANT = "chr17_30310155_A_G_b38"

# Loya et al. 2025 reanalysis of UKB-PPP Olink data: GWAS Catalog accessions of the harmonised summary statistics.
LOYA = {
    # the six-protein intestinal epithelial module (the proteins of the genome-wide hub scan)
    "SLC51B": "GCST90470664", "EPCAM": "GCST90469126", "GPA33": "GCST90469385", "TSPAN8": "GCST90470980",
    "S100A14": "GCST90470515", "CXADR": "GCST90468922",
    # the plasma protein of the neighbouring candidate gene BLMH
    "BLMH": "GCST90468447",
    # other intestinal epithelial proteins measured on the panel
    "S100A16": "GCST90470516", "FABP1": "GCST90469173", "FABP2": "GCST90469174", "FABP6": "GCST90469178",
    "ALPI": "GCST90468285", "CDHR2": "GCST90468679", "CDHR5": "GCST90468680", "CDH17": "GCST90468669",
    "LGALS4": "GCST90469762", "MUC13": "GCST90469963", "MEP1A": "GCST90469887", "GUCA2A": "GCST90469418",
    "REG4": "GCST90470451", "TFF3": "GCST90470837", "AGR2": "GCST90468253",
}
MODULE = ["SLC51B", "EPCAM", "GPA33", "TSPAN8", "S100A14", "CXADR"]
OTHERS = ["BLMH"]
OTHER_EPI = ["S100A16", "FABP1", "FABP2", "FABP6", "ALPI", "CDHR2", "CDHR5", "CDH17", "LGALS4", "MUC13", "MEP1A",
             "GUCA2A", "REG4", "TFF3", "AGR2"]

# Sulfated chenodeoxycholate conjugates whose Open Targets credible sets contain rs11656408: GWAS Catalog accessions
# of the harmonised files read at the variant (the Surendran et al. study has no harmonised file; its credible set
# lead is rs11656408 itself, so its Open Targets lead effect is used).
BA_GWASCAT = {
    "GCST90265282": ("Schlosser", "plasma", "GCDCA-3S"), "GCST90265283": ("Schlosser", "urine", "GCDCA-3S"),
    "GCST90266036": ("Schlosser", "plasma", "TCDCA-3S"), "GCST90266037": ("Schlosser", "urine", "TCDCA-3S"),
    "GCST90200242": ("Chen", "plasma", "TCDCA-3S"),
}
BA_OT_ONLY = {"GCST90245229": ("Surendran", "plasma", "GCDCA-3S")}

# Gallstone disease summary statistics (GWAS Catalog harmonised files and FinnGen R12).
GALL = {
    "UKB": ("GCST90473879", "UK Biobank whole-genome sequencing, ICD-10 K80"),
    "FinnGen": ("K11_CHOLELITH", "FinnGen R12, cholelithiasis"),
}

# GTEx v8 tissues and genes for the eQTL comparison (GTEx v10 has no rows for this variant)
# TMIGD1 is tested by GTEx only where it is expressed (intestine and kidney); the portal refuses other tissues.
GTEX_TISSUES = ["Small_Intestine_Terminal_Ileum", "Colon_Transverse", "Colon_Sigmoid", "Kidney_Cortex", "Artery_Tibial",
                "Whole_Blood"]
GTEX_GENES = ["BLMH", "TMIGD1"]
GTEX_PAIRS = [(g, t) for g in GTEX_GENES for t in GTEX_TISSUES
              if not (g == "TMIGD1" and t in ("Artery_Tibial", "Whole_Blood"))]


def loya_url(acc):
    n = int(acc[4:])
    lo = (n - 1) // 1000 * 1000 + 1
    return (f"http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST{lo:08d}-GCST{lo + 999:08d}/{acc}/"
            f"harmonised/{acc}.h.tsv.gz")


def load_site_file(path):
    """A remote-tabix extract with the file's header line on top (GWAS-SSF harmonised format)."""
    d = pd.read_csv(path, sep="\t", dtype=str)
    if len(d) == 0:
        raise RuntimeError(f"{path} has no rows")
    return d


def site_effect(d, site, chrom_col="chromosome", pos_col="base_pair_location", ea_col="effect_allele",
                oa_col="other_allele", b_col="beta", se_col="standard_error", p_col="p_value"):
    """Effect of the named allele of SITES[site] in a summary-statistics extract (aligned; raises if absent)."""
    c, pos, ea, oa, rs = SITES[site]
    x = d[(d[chrom_col].astype(str).str.replace("chr", "") == c) & (d[pos_col].astype(float).astype(int) == pos)]
    for _, r in x.iterrows():
        a1, a2 = str(r[ea_col]).upper(), str(r[oa_col]).upper()
        b, se, p = float(r[b_col]), float(r[se_col]), float(r[p_col])
        if (a1, a2) == (ea, oa):
            return b, se, p
        if (a1, a2) == (oa, ea):
            return -b, se, p
    raise RuntimeError(f"{site} ({rs}) not found with alleles {ea}/{oa}")


def api(name):
    p = API / name
    if not p.exists():
        raise FileNotFoundError(f"{p} missing; run fetch_data.sh")
    return json.loads(p.read_text())


def write_tsv(df, name):
    df.to_csv(RES / name, sep="\t", index=False, float_format="%.6g")
