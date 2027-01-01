"""Shared settings and loaders for tspan14-type1-proteins (imported by the numbered scripts).

Positions are GRCh38. Protein effects are per copy of the named allele, in standard deviations of the protein level.
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "tspan14-type1-proteins"
HERE = Path(__file__).resolve().parent
RES = HERE / "results"
DL = DATA / SLUG / "dl"
REG = DL / "regions"
API = DL / "api"
OT = DL / "opentargets_26.12"
GWASCAT_ZIP = DL / "gwascat" / "gwas-catalog-associations_ontology-annotated-full.zip"
GWASCAT_STUDIES = DL / "gwascat" / "gwas-catalog-download-studies-v1.0.3.1.tsv"
MANE = DL / "ref" / "MANE.GRCh38.v1.5.summary.txt.gz"
HGNC = DL / "ref" / "hgnc_complete_set.txt.gz"
UNIPROT = DL / "ref" / "uniprot_human_sp_2026_04.tsv.gz"
EQTLGEN = DL / "ref" / "2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz"

LOYA_PMID = "39789286"      # Loya et al. 2025, UKB-PPP Olink reanalysis (one GWAS Catalog study per protein)
THAREJA_PMID = "36168886"   # Thareja et al. 2022, Qatari plasma SomaScan
WESTERN_PMID = "39528825"   # Western et al. 2024, cerebrospinal fluid SomaScan
AGES_PMID = "35078996"      # Gudjonsson et al. 2022, AGES-Reykjavik serum SomaScan

# The locus: the hotspot peak of curated trans associations (the CDH3 lead rs116857892), +-250 kb
GENE = "TSPAN14"
CHROM = "10"
PEAK = 80_454_309
WINDOW = 250_000
START, END = 80_400_000, 80_600_000          # region read from full summary statistics
LEAD_RS, LEAD_POS, LEAD_ALLELE = "rs10748526", 80_513_323, "C"   # the commonest catalog lead; C is the major allele
TOPO = "typeI"                               # the topology class this page tests
# disease and expression variants read at the locus
AD_RS = "rs6586028"        # Alzheimer's disease lead of Bellenguez et al. 2022 (minor allele C protective)
AD2_RS = "rs7080009"       # Alzheimer's disease lead of the EADB 2026 meta-analysis
CD_RS = "rs7097656"        # Crohn's disease lead of Liu et al. 2015 (risk allele G, the major allele)
YANG_RS, YANG_ALLELE = "rs7922621", "A"   # the microglial TSPAN14 variant of Yang et al. 2023 and their risk allele
LD_PAIRS = [(LEAD_RS, AD_RS), (LEAD_RS, AD2_RS), (LEAD_RS, CD_RS), (LEAD_RS, YANG_RS)]

# The 25 curated trans targets within 250 kb of the peak (checked against the rebuild in 01_hotspots.py)
TARGETS = ["ADAM15", "ADGRD1", "AMIGO2", "BCAM", "CDH1", "CDH2", "CDH3", "CDH5", "DSC2", "FGFR4", "IL17RB", "ITGA5",
           "ITGB7", "LAG3", "LILRA2", "MEGF9", "MEP1B", "MET", "PCDH1", "PTPRF", "PTPRM", "SDC1", "SDC4", "SIGLEC10",
           "VCAM1"]
# Reference hotspots of the two plasma clearance receptors (asialoglycoprotein and mannose receptors)
REF_LOCI = {"ASGR1": ("17", 7_310_241), "MRC1": ("10", 17_713_004)}
# AGES-Reykjavik serum SomaScan files streamed for three targets (plain gzip, no index)
AGES = {"GCST90088096": "MET", "GCST90089577": "ITGA5", "GCST90088001": "CDH3"}


def sumstats_dir(acc):
    n = int(acc.replace("GCST", ""))
    lo = (n - 1) // 1000 * 1000 + 1
    return f"http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST{lo:08d}-GCST{lo + 999:08d}/{acc}"


def sumstats_url(acc):
    return f"{sumstats_dir(acc)}/harmonised/{acc}.h.tsv.gz"


def ages_url(acc):
    return f"{sumstats_dir(acc)}/harmonised/{AGES_PMID}-{acc}-EFO_0007937.h.tsv.gz"


def write_tsv(df, name):
    RES.mkdir(parents=True, exist_ok=True)
    df.to_csv(RES / name, sep="\t", index=False, float_format="%.6g", lineterminator="\n")


def read_tsv(name):
    return pd.read_csv(RES / name, sep="\t")


def load_json(path):
    return json.loads(Path(path).read_text())


# ---------------------------------------------------------------- UniProt topology classes
def uniprot_classes():
    """Swiss-Prot human entries keyed by primary gene name (highest annotation score kept) and topology sets.

    typeI: subcellular location text contains "Single-pass type I membrane protein"; typeII: "Single-pass type II
    membrane protein"; signal_anchor: keyword Signal-anchor. The feature-based definitions use one TRANSMEM feature
    plus a signal peptide and an extracellular/lumenal first topological domain (type I), or no signal peptide and a
    cytoplasmic first domain (type II).
    """
    up = pd.read_csv(UNIPROT, sep="\t", dtype=str).fillna("")
    up["ann"] = pd.to_numeric(up["Annotation"].str.extract(r"(\d)")[0], errors="coerce").fillna(0)
    up = up[up["Gene Names (primary)"] != ""].sort_values(["ann", "Entry"], ascending=[False, True])
    up = up.drop_duplicates("Gene Names (primary)")
    U = up.set_index("Gene Names (primary)")
    cc = U["Subcellular location [CC]"]
    ntm = U["Transmembrane"].str.count("TRANSMEM")
    sig = U["Signal peptide"].str.contains("SIGNAL")

    def first_topo(s):
        m = re.search(r'TOPO_DOM (\d+)\.\.\d+; /note="([^"]+)"', s)
        return m.group(2) if m else ""
    ft = U["Topological domain"].map(first_topo)
    sets = {
        "typeI": set(U.index[cc.str.contains("Single-pass type I membrane protein")]),
        "typeII": set(U.index[cc.str.contains("Single-pass type II membrane protein")]),
        "signal_anchor": set(U.index[U["Keywords"].str.contains("Signal-anchor")]),
        "typeI_ft": set(U.index[(ntm == 1) & sig & ft.str.contains("Extracellular|Lumenal")]),
        "typeII_ft": set(U.index[(ntm == 1) & ~sig & ft.str.contains("Cytoplasmic")]),
        "multipass": set(U.index[cc.str.contains("Multi-pass membrane protein")]),
        "gpi": set(U.index[U["Keywords"].str.contains("GPI-anchor")]),
        "secreted": set(U.index[cc.str.contains("Secreted")]),
    }
    return U, sets


def topo_class(g, sets):
    """One label per protein for the composition panel (first matching class wins)."""
    for k, lab in (("typeI", "single-pass type I"), ("typeII", "single-pass type II"), ("multipass", "multi-pass"),
                   ("gpi", "GPI-anchored"), ("secreted", "secreted")):
        if g in sets[k]:
            return lab
    return "other"


# ---------------------------------------------------------------- summary statistics
def load_region(path, hm=False):
    """Rows of a harmonised summary-statistics extract: pos, ea, oa, beta, se, eaf, p, rsid, z."""
    d = pd.read_csv(path, sep="\t", dtype=str)
    if hm:   # older harmonised layout (AGES): the hm_ columns carry the GRCh38 harmonised values
        o = pd.DataFrame({"pos": d["hm_pos"], "ea": d["hm_effect_allele"], "oa": d["hm_other_allele"],
                          "beta": d["hm_beta"], "se": d["standard_error"], "eaf": d["hm_effect_allele_frequency"],
                          "p": d["p_value"], "rsid": d["hm_rsid"]})
    else:
        rs = d["rsid"] if "rsid" in d.columns else d.get("variant_id")
        o = pd.DataFrame({"pos": d["base_pair_location"], "ea": d["effect_allele"], "oa": d["other_allele"],
                          "beta": d["beta"], "se": d["standard_error"], "eaf": d["effect_allele_frequency"],
                          "p": d["p_value"], "rsid": rs})
    for c in ("pos", "beta", "se", "eaf", "p"):
        o[c] = pd.to_numeric(o[c], errors="coerce")
    o = o.dropna(subset=["pos", "beta", "se"])
    o = o[o.se > 0].copy()
    o["pos"] = o["pos"].astype(int)
    o["z"] = o["beta"] / o["se"]
    return o.reset_index(drop=True)


def at_allele(o, rsid, allele):
    """The row of rsid with beta, z, and eaf expressed per copy of `allele`; None if the variant is absent."""
    h = o[o.rsid == rsid]
    if len(h) == 0:
        return None
    if len(h) > 1:
        h = h[(h.ea == allele) | (h.oa == allele)]
        if len(h) != 1:
            raise RuntimeError(f"{rsid}: {len(h)} rows")
    h = h.iloc[0].copy()
    if h.ea == allele:
        return h
    if h.oa == allele:
        h["beta"], h["z"], h["eaf"] = -h.beta, -h.z, 1 - h.eaf
        h["ea"], h["oa"] = h.oa, h.ea
        return h
    raise RuntimeError(f"{rsid}: allele {allele} not in {h.ea}/{h.oa}")


def study_map(st, pmid, name2sym=None):
    """GWAS Catalog studies of one publication mapped to gene symbols (by trait text)."""
    s = st[st["PUBMED ID"] == pmid].copy()
    if pmid == LOYA_PMID:
        s = s[s["DISEASE/TRAIT"].str.endswith(" protein levels", na=False)]
        s["syms"] = s["DISEASE/TRAIT"].str.replace(" protein levels", "", regex=False).map(
            lambda x: [t for t in re.split(r"[_;,/ ]+", x) if t])
    elif pmid == AGES_PMID:
        s["syms"] = s["DISEASE/TRAIT"].str.extract(r"^Serum levels of protein (.+)$")[0].fillna("").map(
            lambda x: [t for t in re.split(r"[.;,/ ]+", x) if t])
    else:
        def nm(t):
            t = re.sub(r"\s*\(analyte [^)]*\)", "", t.strip())
            t = re.sub(r"^Cerebrospinal fluid protein ", "", t)
            t = re.sub(r"\s+levels?$", "", t, flags=re.I).strip().lower()
            g = name2sym.get(t, "")
            return [g] if g else []
        s["syms"] = s["DISEASE/TRAIT"].map(nm)
    return s


def name_index(U):
    """Lower-case UniProt recommended and alternative protein names -> primary gene name."""
    out = {}
    for g, pn in zip(U.index, U["Protein names"]):
        out.setdefault(re.split(r" \(", pn)[0].strip().lower(), g)
    for g, pn in zip(U.index, U["Protein names"]):
        for alt in re.findall(r"\(([^()]*)\)", pn):
            out.setdefault(alt.strip().lower(), g)
    return out
