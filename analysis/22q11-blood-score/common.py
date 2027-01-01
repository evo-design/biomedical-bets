"""Shared settings and helpers for the 22q11-blood-score analysis.

The score:
  genes     HGNC protein-coding genes whose cytoband ("location") is 22q11.21;
  arrays    single-symbol probes, highest-mean probe per gene (largest interquartile range instead in the three
            matrices deposited centered on each probe's median, CENTERED below), log2(x - min + 1) if the 95th
            percentile exceeds 100 and the minimum is <= 0 (log2(max(x, 1)) otherwise), then quantile normalisation
            of all samples of a matrix (the "with quantile normalisation" setting; "without" skips that last step);
  RNA-seq   NCBI gene counts as log2(CPM + 1); deposited FPKM as log2(FPKM + 1);
  expressed genes whose mean in the cohort's non-carriers or controls is above the median of all genes;
  z         per-gene z against the controls of the same matrix (SD floor 0.1), controls scored leave-one-out;
  region    mean z over expressed 22q11.21 genes (needs at least 8); the primary call is region z < -3;
  re-scaled the region score re-standardised by the controls' region scores (leave-one-out for controls); an
            exploratory call is a re-standardised score below -3 with a global median z above -0.5 (a check
            against globally shifted arrays).
"""
import csv
import gzip
import io
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

SLUG = "22q11-blood-score"
GEO = DATA / SLUG / "geo"
WORK = DATA / SLUG / "work"          # gene-level matrices and sample labels (not published)
HGNC = PUBLIC / "data" / "hgnc" / "hgnc_complete_set.tsv"
RES = HERE / "results"
FIG = HERE / "figures"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / SLUG

TARGET = "22q11.21"
SD_FLOOR = 0.1
THRESH = -3.0
GLOBAL_QC = -0.5
MIN_GENES = 8
MIN_HC = 10           # controls needed for a scanned matrix (5 for the GSE59216 calibration matrices)

# The 47 matrices of the scan. Six are tissue, not blood (lung: GSE47460 on two platforms, GSE117261, GSE113439;
# skeletal muscle: GSE128470, GSE143323), as stated in their GEO sample records.
SCAN = ["GSE112057", "GSE113439", "GSE117261", "GSE119600", "GSE124326", "GSE128470", "GSE143323", "GSE16059",
        "GSE17048", "GSE17114", "GSE17590", "GSE18781", "GSE19314", "GSE19738", "GSE21521", "GSE21942", "GSE22098",
        "GSE22356", "GSE23848", "GSE25101", "GSE27383", "GSE28042", "GSE33463", "GSE33566", "GSE3365",
        "GSE34608-GPL6480", "GSE37912", "GSE38484", "GSE38958", "GSE41890", "GSE42834", "GSE47460-GPL14550",
        "GSE47460-GPL6480", "GSE49454", "GSE59216-GPL10558", "GSE59216-GPL6947", "GSE65391", "GSE68004", "GSE73461",
        "GSE73754", "GSE7753", "GSE80060", "GSE83456", "GSE8650-GPL96", "GSE93606", "GSE94648", "GSE98793"]
# Matrices deposited as log values centered on each probe's median across samples, so every probe's mean is near zero
# and the highest-mean pick is arbitrary. In these the probe per gene is the one with the largest interquartile range
# across samples. Step 1 checks the property in every array matrix and stops if a matrix outside this list has it,
# or one in the list lacks it (is_centered).
CENTERED = ["GSE21521", "GSE42834", "GSE83456"]
TISSUE = {"GSE47460-GPL14550": "lung", "GSE47460-GPL6480": "lung", "GSE117261": "lung", "GSE113439": "lung",
          "GSE128470": "muscle", "GSE143323": "muscle"}
CALIB = ["GSE59216-GPL10558", "GSE59216-GPL6947"]
NONINFLAMED = ["HC", "SCZ", "BD", "MDD"]      # non-inflamed non-carriers for the false-call rate
PSYCH = ["SCZ", "BD", "MDD"]
INFLAMED_SERIES = ["GSE68004", "GSE73461", "GSE49454", "GSE65391"]   # Kawasaki disease (2) and SLE (2)
# composition proxy genes (neutrophil and lymphocyte markers)
NEUT = ["FCGR3B", "CXCR2", "CSF3R", "FPR1", "MNDA", "CMTM2", "FFAR2", "MME"]
LYMPH = ["CD3E", "CD3D", "CD247", "LCK", "CD2", "CD5", "CD6", "CD79A", "MS4A1", "CD19"]


def tissue(stem):
    return TISSUE.get(stem, "blood")


def gse_of(stem):
    return stem.split("-")[0]


# ---------------------------------------------------------------- annotation

def hgnc_bands():
    hg = pd.read_csv(HGNC, sep="\t", dtype=str, usecols=["symbol", "location", "locus_group"])
    hg = hg[hg.locus_group == "protein-coding gene"].dropna(subset=["location"])
    return pd.Series(hg.location.str.strip().values, index=hg.symbol.values)


SYMCOLS = ["IDENTIFIER", "Gene symbol", "Gene Symbol", "Symbol", "GENE_SYMBOL", "ILMN_Gene", "SYMBOL",
           "Gene_Symbol", "GeneSymbol", "gene_symbol", "ORF"]


def _open(path):
    return gzip.open(path, "rt", errors="replace") if str(path).endswith(".gz") else open(path, errors="replace")


def ncbi_symbols():
    ann = pd.read_csv(GEO / "_gpl" / "Human.GRCh38.p13.annot.tsv.gz", sep="\t", dtype=str, usecols=["GeneID", "Symbol"])
    return dict(zip(ann.GeneID, ann.Symbol))


_gpl_cache = {}


def load_gpl(gpl):
    """Probe ID -> single gene symbol (probes with several symbols dropped)."""
    if gpl in _gpl_cache:
        return _gpl_cache[gpl]
    fn = GEO / "_gpl" / f"{gpl}.annot.gz"
    if not fn.exists():
        fn = GEO / "_gpl" / f"{gpl}_platform_table.txt"
    if not fn.exists():
        raise FileNotFoundError(f"no annotation for {gpl}")
    lines, inside = [], False
    with _open(fn) as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                inside = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if inside:
                lines.append(line)
    if not lines:
        raise RuntimeError(f"empty platform table {fn}")
    df = pd.read_csv(io.StringIO("".join(lines)), sep="\t", dtype=str, low_memory=False, on_bad_lines="warn")
    col = next((c for c in SYMCOLS if c in df.columns), None)
    if col is None and "gene_assignment" in df.columns:
        def _ga(x):
            syms = {e.split(" // ")[1].strip() for e in x.split(" /// ") if len(e.split(" // ")) > 1}
            syms.discard("---")
            syms.discard("")
            return syms.pop() if len(syms) == 1 else ""
        sym = df["gene_assignment"].fillna("").map(_ga)
    elif col is None and "ENTREZ_GENE_ID" in df.columns:
        e2s = ncbi_symbols()
        sym = df["ENTREZ_GENE_ID"].fillna("").astype(str).str.strip().map(lambda e: e2s.get(e, ""))
    elif col is None:
        raise RuntimeError(f"no symbol column in {fn}: {list(df.columns)[:30]}")
    else:
        sym = df[col].fillna("").astype(str).str.strip()
    m = pd.Series(sym.values, index=df["ID"].astype(str).values)
    m = m[(m != "") & (~m.str.contains("///")) & (~m.str.contains(" // ")) & (m != "---")]
    _gpl_cache[gpl] = m
    return m


# ---------------------------------------------------------------- series matrices

def read_matrix(path):
    """Return (platform id, sample metadata DataFrame in the GEO column layout, data table or None)."""
    gpl, meta_rows, table, inside = None, {}, [], False
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                inside = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if inside:
                table.append(line)
                continue
            if line.startswith("!Series_platform_id") and gpl is None:
                gpl = re.findall(r"GPL\d+", line)[0]
            if line.startswith("!Sample_platform_id"):
                gpl = re.findall(r"GPL\d+", line)[0]
            if not line.strip() or not line.startswith("!Sample_"):
                continue
            parts = next(csv.reader([line.rstrip("\n")], delimiter="\t"))
            key, vals = parts[0][8:], parts[1:]
            if key.startswith("characteristics"):
                for i, v in enumerate(vals):
                    if ":" in v:
                        kk, vv = v.split(":", 1)
                        kk = "char_" + re.sub(r"\W+", "_", kk.strip().lower())
                    else:
                        kk, vv = "char_misc", v
                    meta_rows.setdefault(kk, [""] * len(vals))
                    meta_rows[kk][i] = (meta_rows[kk][i] + " | " + vv.strip()) if meta_rows[kk][i] else vv.strip()
            elif key in ("geo_accession", "title", "source_name_ch1"):
                meta_rows[key] = vals
    n = len(meta_rows.get("geo_accession", []))
    if n == 0:
        raise RuntimeError(f"no samples in {path}")
    for k in list(meta_rows):
        if len(meta_rows[k]) != n:
            meta_rows[k] = (meta_rows[k] + [""] * n)[:n]
    meta = pd.DataFrame(meta_rows).astype(object)
    data = None
    if len(table) >= 2:
        data = pd.read_csv(io.StringIO("".join(table)), sep="\t", index_col=0, low_memory=False)
        data.index = data.index.astype(str)
        data = data.apply(pd.to_numeric, errors="coerce").dropna(how="all")
    return gpl, meta, data


def log_transform(df):
    vals = df.values[~np.isnan(df.values)]
    p95 = np.percentile(vals, 95)
    if p95 > 100:
        mn = np.nanmin(df.values)
        if mn <= 0:
            return np.log2(df - mn + 1), f"log2(x-min+1), min={mn:.1f}"
        return np.log2(df.clip(lower=1)), "log2(max(x,1))"
    return df, f"already log (p95={p95:.1f})"


def _collapse(df, p2s, stat):
    """One probe per gene symbol: the probe with the largest stat(df) (stable order for ties)."""
    df = df.loc[df.index.intersection(p2s.index)]
    sym = p2s.loc[df.index].values
    order = np.argsort(-stat(df), kind="stable")
    d2, s2 = df.iloc[order], sym[order]
    keep = ~pd.Series(s2).duplicated().values
    out = d2[keep].copy()
    out.index = s2[keep]
    return out


def collapse_maxmean(df, p2s):
    """Highest-mean probe per gene symbol (stable order for ties)."""
    return _collapse(df, p2s, lambda d: d.mean(axis=1).values)


def collapse_maxiqr(df, p2s):
    """Probe with the largest interquartile range across samples per gene symbol (stable order for ties); used for
    matrices centered on each probe's median, where probe means carry no information about expression level."""
    return _collapse(df, p2s, lambda d: (d.quantile(0.75, axis=1) - d.quantile(0.25, axis=1)).values)


def is_centered(df, tol=0.25):
    """True if 95% of probes have an absolute median across samples below tol (values centered per probe)."""
    return bool(np.nanpercentile(np.abs(df.median(axis=1).values), 95) < tol)


def qnorm(X, ties="original"):
    """Quantile normalisation of the columns of X. Tied values within a column get distinct ranks: in the order of
    NumPy's default sort and stored as float32 ("original"), or in their row order ("stable"). The two differ only for matrices with many
    tied values (RNA-seq zeros, low-precision deposits)."""
    a = X.values.astype(float)
    if ties == "original":
        r = np.argsort(np.argsort(a, axis=0), axis=0)
        out = np.sort(a, axis=0).mean(axis=1)[r].astype(np.float32).astype(float)
    elif ties == "stable":
        r = np.argsort(np.argsort(a, axis=0, kind="stable"), axis=0, kind="stable")
        out = np.sort(a, axis=0).mean(axis=1)[r]
    else:
        raise ValueError(ties)
    return pd.DataFrame(out, index=X.index, columns=X.columns)


# ---------------------------------------------------------------- sample labels (from GEO metadata only)
# label: diagnosis code, 'HC' for healthy controls, None to exclude. One sample per person (earliest visit).

def _r(d, label, person=None, batch=None, visit=None):
    out = pd.DataFrame({"gsm": d["geo_accession"].values, "label": np.asarray(label, dtype=object)})
    out["person"] = person if person is not None else d["geo_accession"].values
    out["visit"] = visit if visit is not None else 0
    return out


def load_groups(stem, d):
    d = d.fillna("")
    c = lambda k: d[k] if k in d.columns else pd.Series("", index=d.index)  # noqa: E731
    if stem == "GSE65391":
        sp = d.source_name_ch1.str.split(",")
        g = _r(d, c("char_disease_state").map({"SLE": "SLE", "Healthy": "HC"}), sp.str[1].str.strip(), None,
               sp.str[2].str.strip().str.extract(r"V(\d+)")[0].astype(float))
    elif stem == "GSE49454":
        g = _r(d, c("char_group").map({"SLE": "SLE", "Healthy control of SLE": "HC"}),
               d.title.str.replace(r"V\d+$", "", regex=True), None, d.title.str.extract(r"V(\d+)$")[0].astype(float))
    elif stem == "GSE22098":
        g = _r(d, c("char_illness").map({"PSLE": "SLE", "ASLE": "SLE", "Still": "SJIA", "Staph": "BACT",
                                         "Strep": "BACT", "": "HC"}))
    elif stem == "GSE8650-GPL96":
        lab = c("char_illness").map({"JIA Systemic Onset": "SJIA", "SLE": "SLE", "Healthy": "HC", "PAPA": "PAPA"})
        il1 = c("char_treatment").str.contains("Kineret|naki|IL-1|IL1", case=False, regex=True)
        lab = lab.where(~il1, None)
        g = _r(d, lab, d.title.str.replace(r"^PBMCs__", "", regex=True).str.split(r"[ _]").str[0])
    elif stem == "GSE80060":
        lab = c("char_disease_status").map({"SJIA": "SJIA", "Healthy": "HC"})
        g = _r(d, lab.where(c("char_visit").isin(["Day1_BL", ""]) | (c("char_disease_status") == "Healthy"), None))
    elif stem == "GSE17590":
        lab = c("char_illness").map({"SoJIA": "SJIA", "ped Healthy": "HC"})
        g = _r(d, lab.where((c("char_time_point") == "Day 1") | (c("char_illness") == "ped Healthy"), None))
    elif stem == "GSE7753":
        g = _r(d, c("char_misc").map({"new onset sJIA": "SJIA", "normal control": "HC"}))
    elif stem == "GSE21521":
        od, src = c("char_original_diagnosis"), d.source_name_ch1
        lab = pd.Series(None, index=d.index, dtype=object)
        lab[(od == "healthy control") | (src == "CTRL")] = "HC"
        lab[(od == "systemic JIA") | (src == "Systemic")] = "SJIA"
        lab[od.isin(["RF- polyarticular JIA", "oligoarticular JIA", "PolyRF-", "ExtendedOligo"]) |
            src.isin(["RF- polyarthritis", "oligoarthritis", "Peripheral blood mononuclear cells, RF- polyarthritis",
                      "PolyRF-", "ExtendedOligo"])] = "JIA"
        lab[src.isin(["Peripheral blood mononuclear cells, RF+ polyarthritis", "PolyRF+"]) | (od == "PolyRF+")] = "JIA_RFpos"
        lab[src.isin(["ERA"]) | (od == "ERA")] = "ERA"
        g = _r(d, lab)
    elif stem == "GSE112057":
        g = _r(d, c("char_disease_state_diagnosis_").map({"Crohn's Disease": "CD", "Ulcerative Colitis": "UC",
                                                          "Polyarticular JIA": "JIA", "Oligoarticular JIA": "JIA",
                                                          "Systemic JIA": "SJIA", "Control": "HC"}))
    elif stem == "GSE128470":
        g = _r(d, c("char_disease_state").map({"Dermatomyositis": "DM", "Normal": "HC", "Inclusion body myositis": "IBM",
                                               "Polymyositis": "PM", "Necrotizing myopathy": "IMNM",
                                               "Nonspecific myositis": "NSM"}))
    elif stem == "GSE143323":
        g = _r(d, c("char_patient_diagnosis").map({"dermatomyositis": "DM", "normal": "HC"}))
    elif stem == "GSE42834":
        main = d.title.str.contains(r"(training|test|validation) set$", regex=True)
        lab = d.title.str.split(" ").str[0].map({"Control": "HC", "TB": "TB", "Sarcoid": "SARC", "Cancer": "LUNGCA",
                                                 "Pneumonia": "PNEUMONIA"})
        g = _r(d, lab.where(main, None))
    elif stem == "GSE83456":
        g = _r(d, c("char_disease_state").map({"HC": "HC", "Sarcoid": "SARC", "EPTB": "TB", "PTB": "TB"}))
    elif stem == "GSE34608-GPL6480":
        g = _r(d, c("char_disease_state").map({"sarcoidosis": "SARC", "control": "HC", "tuberculosis": "TB"}))
    elif stem == "GSE19314":
        g = _r(d, c("char_diagnosis").map({"Sarcoidosis": "SARC", "Healthy": "HC", "Hypersensitivity Pnemonitis": "HP"}))
    elif stem == "GSE18781":
        g = _r(d, c("char_disease_state").map({"Control": "HC", "Axial Spondyloarthropathy": "AS", "Sarcoidosis": "SARC"}))
    elif stem == "GSE37912":
        g = _r(d, c("char_diagnosis").map({"Healthy": "HC", "Complicated sarcoidosis": "SARC",
                                           "Uncomplicated sarcoidosis": "SARC"}))
    elif stem == "GSE93606":
        t0 = d.title.str.contains("Timepoint 0")
        lab = c("char_disease_state").map({"Idiopathic Pulmonary Fibrosis": "IPF", "control": "HC"}).where(t0, None)
        g = _r(d, lab, d.title.str.split(",").str[0].values)
    elif stem == "GSE33566":
        g = _r(d, d.source_name_ch1.map({"idiopathic pulmonary fibrosis (IPF)_PBB": "IPF", "healthy control (N)_PBB": "HC"}))
    elif stem == "GSE38958":
        g = _r(d, c("char_diagnosis").map({"Idiopathic pulmonary fibrosis (IPF)": "IPF", "Healthy control": "HC"}))
    elif stem == "GSE28042":
        g = _r(d, c("char_disease_status").map({"idiopathic pulmonary fibrosis (IPF)": "IPF", "control": "HC"}))
    elif stem in ("GSE47460-GPL14550", "GSE47460-GPL6480"):
        ds, st = c("char_disease_state"), c("char_ild_subtype")
        lab = pd.Series(None, index=d.index, dtype=object)
        lab[ds == "Control"] = "HC"
        lab[ds == "Chronic Obstructive Lung Disease"] = "COPD"
        lab[(ds == "Interstitial lung disease") & (st == "2-UIP/IPF")] = "IPF"
        lab[(ds == "Interstitial lung disease") & st.str.startswith("9-")] = "HP"
        lab[(ds == "Interstitial lung disease") & st.str.startswith("3-")] = "NSIP"
        g = _r(d, lab)
    elif stem == "GSE33463":
        g = _r(d, c("char_disease_status").map({"Idiopathic Pulmonary Arterial Hypertension": "IPAH", "control": "HC",
                                                "Scleroderma with Pulmonary Arterial Hypertension": "SSC_PAH",
                                                "Scleroderma only": "SSC", "Interstitial Lung Disease": "ILD"}))
    elif stem == "GSE22356":
        g = _r(d, c("char_disease_state").map({"Idiopathic Pulmonary Arterial Hypertension": "IPAH",
                                               "Normal (no pulmonary hypertension)": "HC",
                                               "Scleroderma with Pulmonary Hypertension": "SSC_PAH",
                                               "Scleroderma without Pulmonary Hypertension": "SSC"}))
    elif stem == "GSE117261":
        g = _r(d, c("char_pah_subtype").map({"IPAH": "IPAH", "Failed Donor": "HC", "APAH": "APAH", "FPAH": "FPAH"}))
    elif stem == "GSE113439":
        g = _r(d, c("char_disease_state").map({"idiopathic PAH patient": "IPAH", "normal control": "HC",
                                               "patient with PAH and CHD": "APAH", "patient with PAH and CTD": "APAH"}))
    elif stem == "GSE73461":
        g = _r(d, c("char_category").map({"KD": "KD", "Control": "HC", "Definite Bacterial": "BACT",
                                          "Definite Viral": "VIRAL", "Uncertain": "UNCERTAIN", "JIA": "JIA", "HSP": "HSP"}))
    elif stem == "GSE68004":
        g = _r(d, c("char_final_condition").map({"cKD": "KD", "inKD": "KD", "healthy": "HC", "HAdV": "VIRAL",
                                                 "GAS": "BACT", "GAS/SF": "BACT"}))
    elif stem == "GSE17048":
        g = _r(d, d.source_name_ch1.map({"blood, HC": "HC", "blood, PPMS": "MS", "blood, RRMS": "MS", "blood, SPMS": "MS"}))
    elif stem == "GSE41890":
        person = d.title.str.extract(r"\[(.*)\]")[0].str[:6]
        ds = c("char_disease_status")
        g = _r(d, ds.map({"control": "HC", "relapse": "MS", "remission": "MS"}), person.values, None,
               ds.map({"control": 0, "relapse": 1, "remission": 2}).values)
    elif stem == "GSE21942":
        g = _r(d, c("char_disease_state").map({"healthy": "HC", "multiple sclerosis": "MS"}))
    elif stem == "GSE38484":
        g = _r(d, c("char_status").map({"schizophrenia (SCZ)": "SCZ", "CONTROL": "HC"}))
    elif stem == "GSE27383":
        g = _r(d, c("char_disease_state").map({"healthy control": "HC",
                                               "acutely admitted, severely psychotic schizophrenia patient": "SCZ",
                                               "remitted schizophrenia patient": "SCZ"}))
    elif stem == "GSE98793":
        g = _r(d, c("char_subject_group").map({"CASE; major depressive disorder (MDD) patient": "MDD",
                                               "CNTL; healthy control": "HC"}))
    elif stem == "GSE119600":
        g = _r(d, c("char_condition").map({"Crohn's disease": "CD", "ulcerative colitis": "UC",
                                           "primary biliary cholangitis": "PBC", "control": "HC",
                                           "primary sclerosing cholangitis": "PSC"}))
    elif stem == "GSE94648":
        g = _r(d, c("char_subject_status").map({"Crohn's disease (CD) patient": "CD", "Ulcerative colitis (UC) patient": "UC",
                                                "non-IBD (inflammatory bowel disease) control": "HC"}))
    elif stem == "GSE3365":
        g = _r(d, d.source_name_ch1.map({"PBMCs from Crohn's Disease subject": "CD", "PBMCs from Normal subject": "HC",
                                         "PBMCs from Ulcerative Colitis subject": "UC"}))
    elif stem == "GSE73754":
        g = _r(d, c("char_disease").map({"Ankylosing Spondylitis": "AS", "healthy control": "HC"}))
    elif stem == "GSE25101":
        g = _r(d, c("char_disease_status").map({"Ankylosing spondylitis patient": "AS", "Normal control": "HC"}))
    elif stem == "GSE16059":
        g = _r(d, c("char_diagnonsis").map({"unaffected": "HC", "CFS": "MECFS", "ICF": "ICF"}), c("char_twin_pair").values)
    elif stem == "GSE17114":
        g = _r(d, c("char_affected_status").map({"BD patient": "BEHCET", "control": "HC"}))
    elif stem == "GSE19738":
        lab = c("char_disease").map({"healthy": "HC", "major depressive disorder (MDD)": "MDD"})
        g = _r(d, lab.where(c("char_treatment") == "none", None))
    elif stem == "GSE124326":
        g = _r(d, c("char_bipolar_disorder_diagnosis").map({"Control": "HC", "BP1": "BD", "BP2": "BD"}))
    elif stem == "GSE23848":
        g = _r(d, c("char_disease_state").map({"Bipolar depressed": "BD", "Healthy control": "HC"}))
    elif stem in ("GSE59216-GPL6947", "GSE59216-GPL10558"):
        g = _r(d, c("char_diagnosis").map({"patient": "DEL22Q11", "healthy control": "HC"}))
    else:
        raise KeyError(f"no label rule for {stem}")
    g["stem"] = stem
    g["label"] = g["label"].astype(object).where(g["label"].notna(), None)
    # one sample per person: earliest visit
    if g["person"].duplicated().any():
        keep = []
        for _, sub in g[g.label.notna()].groupby(["person", "label"]):
            keep.append(sub.sort_values("visit", kind="stable").index[0])
        g.loc[~g.index.isin(keep), "label"] = None
    return g


# ---------------------------------------------------------------- scoring

def zscores(X, hc):
    """Per-gene z against controls (SD floor); each control is scored leave-one-out."""
    H = X[hc].values.astype(float)
    n = H.shape[1]
    mu = H.mean(axis=1)
    sd = np.clip(H.std(axis=1, ddof=1), SD_FLOOR, None)
    Z = X.sub(mu, axis=0).div(sd, axis=0)
    S1, S2 = H.sum(axis=1, keepdims=True), (H ** 2).sum(axis=1, keepdims=True)
    m = (S1 - H) / (n - 1)
    v = (S2 - H ** 2 - (n - 1) * m ** 2) / (n - 2)
    Z[hc] = (H - m) / np.clip(np.sqrt(np.clip(v, 0, None)), SD_FLOOR, None)
    return Z


def restd(r, hc):
    """Re-standardise a score by the controls' distribution; each control is scored leave-one-out."""
    h = r[hc].values.astype(float)
    n = len(h)
    out = (r - h.mean()) / h.std(ddof=1)
    m = (h.sum() - h) / (n - 1)
    v = ((h ** 2).sum() - h ** 2 - (n - 1) * m ** 2) / (n - 2)
    out[hc] = (h - m) / np.sqrt(np.clip(v, 1e-12, None))
    return out


def region_scores(X, hc, bands, other_bands=True):
    """X: genes x samples (log scale), hc: control columns. Returns the region mean z, the exploratory re-standardised
    score, the global median z, the gene list, the z matrix and per-band mean z of other bands (>= 8 genes)."""
    mh = X[hc].mean(axis=1)
    Xe = X[mh > mh.median()]
    Z = zscores(Xe, hc)
    b = bands.reindex(Z.index).dropna()
    tg = list(b.index[b == TARGET])
    reg = Z.loc[tg].mean(axis=0)
    out = dict(reg=reg, rs=restd(reg, hc), gm=Z.median(axis=0), genes=tg, Z=Z)
    if other_bands:
        other = b[~b.str.startswith("22q")]
        nb = {band: Z.loc[gg.index].mean(axis=0) for band, gg in other.groupby(other) if len(gg) >= MIN_GENES}
        out["NB"] = pd.DataFrame(nb)
    return out


def auc_lower(pos, neg):
    """Probability that a positive scores LOWER than a negative (ties count one half)."""
    pos = np.asarray(pos, float)
    neg = np.asarray(neg, float)
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    return ((pos[:, None] < neg[None, :]).sum() + 0.5 * (pos[:, None] == neg[None, :]).sum()) / (len(pos) * len(neg))


def wilson(k, n, z=1.959963984540054):
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


def ppv(sens, fpr, prev):
    return sens * prev / (sens * prev + fpr * (1 - prev))
