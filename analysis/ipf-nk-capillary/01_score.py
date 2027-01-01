#!/usr/bin/env python3
"""Step 01: process every cohort and score the modules.

For each stratum it writes results/scores/<stratum>.tsv (one row per sample: unit, label, sample annotations, module
z scores, and the leave-one-out NK score of control samples) and appends the random-module negative control to
results/random_modules.tsv: N_RANDOM modules of 8 genes drawn at random from the genes of the matrix (NK and
capillary genes excluded), each used as the only covariate of the IPF coefficient, as for the capillary module.
results/n01.json records, per stratum, the genes present for each module and the sample count per label.
"""
import numpy as np
import pandas as pd
from statsmodels.regression.linear_model import OLS
from statsmodels.tools.tools import add_constant

from common import *

(RES / "scores").mkdir(parents=True, exist_ok=True)
fh = open(RES / "01_score_log.txt", "w")
N01 = {}  # per stratum: genes present per scored module and sample counts per label (results/n01.json)


def gse47460(plat):
    p2s = load_gpl14550(GEO / "GPL14550_full_table.txt") if plat == "GPL14550" else load_annot_gds(GEO / "GPL6480.annot.gz")
    ch, info, data = read_series_matrix(GEO / f"GSE47460-{plat}_series_matrix.txt.gz")
    lab = {}
    for g, c in ch.items():
        ds, sub = c.get("disease state", ""), c.get("ild subtype", "")
        if ds == "Control":
            lab[g] = "HC"
        elif ds.startswith("Chronic Obstructive"):
            lab[g] = "COPD"
        elif sub.startswith("2-UIP"):
            lab[g] = "IPF"
        elif sub.startswith("3-NSIP"):
            lab[g] = "NSIP"
        elif sub.startswith("9-Hyper"):
            lab[g] = "HP"
    X = quantile_normalise(collapse(data, p2s, fh, plat), fh, plat)
    return X, pd.Series(lab), None, {}


def gse32537():
    ch, info, data = read_series_matrix(GEO / "GSE32537_series_matrix.txt.gz")
    m = {"IPF/UIP": "IPF", "control": "HC", "NSIP": "NSIP", "RB-ILD": "RBILD"}
    lab = pd.Series({g: m[c["final diagnosis"]] for g, c in ch.items() if c.get("final diagnosis") in m})
    rep = pd.Series({g: c.get("repository") for g, c in ch.items()})
    log(fh, f"  GSE32537 repository by label: {pd.crosstab(lab, rep.loc[lab.index]).to_dict()}")
    X = quantile_normalise(collapse(data, load_annot_gds(GEO / "GPL6244.annot.gz"), fh, "GPL6244"), fh, "GSE32537")
    return X, lab, None, {"repository": rep}


def gse150910():
    ch, info, _ = read_series_matrix(GEO / "GSE150910_series_matrix.txt.gz", want_data=False)
    title = dict(zip(info["Sample_geo_accession"], info["Sample_title"]))
    meta = pd.DataFrame({title[g]: {"dx": c["diagnosis"], "inst": c["institution"], "stype": c["sample type"]}
                         for g, c in ch.items()}).T
    C = pd.read_csv(GEO / "GSE150910_gene-level_count_file.csv.gz", index_col=0)
    log(fh, f"  GSE150910 counts {C.shape}; columns matched {len(set(C.columns) & set(meta.index))}; "
            f"duplicate symbols {int(C.index.duplicated().sum())}")
    if C.index.duplicated().any():
        C = C.groupby(level=0).sum()
    X = logcpm_qn(C[meta.index], fh, "GSE150910")
    lab = meta["dx"].map({"ipf": "IPF", "control": "HC", "chp": "CHP"})
    return X, lab, None, {"inst": meta["inst"], "stype": meta["stype"]}


def gse134692():
    e2s = ens2sym()
    des = pd.read_csv(GEO / "GSE134692_design.txt.gz", sep="\t", dtype=str).set_index("sample_id")
    Lc = pd.read_csv(GEO / "GSE134692_tmm_normalized_and_filtered_log2CPM.txt.gz", sep="\t", index_col=0)
    ann = pd.read_csv(GEO / "GSE134692_gene_annotation.txt.gz", sep="\t", dtype=str).set_index("ensembl")["GeneName"]
    Lc.index = pd.Index([ann.get(i, e2s.get(i, i)) for i in Lc.index], dtype=object)
    Lc = Lc.loc[~Lc.index.duplicated(keep="first")]
    des = des.loc[[c for c in Lc.columns if c in des.index]]
    dedup = des[~des["Sample.property"].duplicated(keep="first")]  # one library per lung sample
    log(fh, f"  GSE134692 de-duplicated by Sample.property: {len(des)} -> {len(dedup)}")
    X = quantile_normalise(Lc[dedup.index], fh, "GSE134692")
    lab = dedup["DiseaseStatus"].map({"IPF": "IPF", "Normal": "HC", "ALI": "ALI"})
    return X, lab, None, {"batch": dedup["Batch"]}


def gse10667():
    ch, info, data = read_series_matrix(GEO / "GSE10667_series_matrix.txt.gz")
    lab = {}
    for g, c in zip(info["Sample_geo_accession"], info["Sample_source_name_ch1"]):
        s = c.lower()
        lab[g] = "HC" if "control" in s else ("IPF_AE" if ("exacerbation" in s or "dad" in s or "diffuse alveolar" in s)
                                               else "IPF")
    X = quantile_normalise(collapse(data, load_annot_gds(GEO / "GPL4133.annot.gz"), fh, "GPL4133"), fh, "GSE10667")
    return X, pd.Series(lab), None, {}


def gse110147():
    ch, info, data = read_series_matrix(GEO / "GSE110147_series_matrix.txt.gz")
    m = {"Idiopathic pulmonary fibrosis": "IPF", "Normal control": "HC", "Non-specific interstitial pneumonia": "NSIP",
         "Mixed IPF-NSIP": "MIXED"}
    lab = pd.Series({g: m[c["disease state"]] for g, c in ch.items() if c.get("disease state") in m})
    X = quantile_normalise(collapse(data, load_annot_gds(GEO / "GPL6244.annot.gz"), fh, "GPL6244"), fh, "GSE110147")
    return X, lab, None, {}


def gse124685():
    ch, info, _ = read_series_matrix(GEO / "GSE124685_series_matrix.txt.gz", want_data=False)
    F = pd.read_csv(GEO / "GSE124685_FPKM_Matrix_84_samples.txt.gz", sep="\t")
    gsm = [c for c in F.columns if c.startswith("GSM")]
    F = F.set_index("gene_short_name")[gsm]
    F = F.loc[F.index.notna() & (F.index != "-")]
    mean = F.mean(axis=1).values
    F = F.iloc[np.lexsort((np.arange(len(mean)), -mean))]
    F = F[~F.index.duplicated()]
    X = quantile_normalise(np.log2(F + 1), fh, "GSE124685")
    title = dict(zip(info["Sample_geo_accession"], info["Sample_title"]))
    lab = pd.Series({g: ("HC" if c["disease state"] == "healthy donor" else "IPF") for g, c in ch.items()})
    donor = pd.Series({g: "D" + title[g].split(".")[0] for g in ch})
    return X, lab, donor, {}


def gse213001():
    e2s = ens2sym()
    ch, info, _ = read_series_matrix(GEO / "GSE213001_series_matrix.txt.gz", want_data=False)
    title = dict(zip(info["Sample_geo_accession"], info["Sample_title"]))
    C = pd.read_csv(GEO / "GSE213001_Entrez-IDs-Lung-IPF-GRCh38-p12-raw_counts.csv.gz", index_col=0)
    C.index = pd.Index([e2s.get(i, None) for i in C.index], dtype=object)
    C = C.loc[C.index.notna()].groupby(level=0).sum()
    t2g = {v: k for k, v in title.items()}
    C = C[[c for c in C.columns if c in t2g]]
    C.columns = [t2g[c] for c in C.columns]
    log(fh, f"  GSE213001 counts mapped to symbols {C.shape}")
    lab = pd.Series({g: {"IPF": "IPF", "NDC": "HC", "ILD": "ILD", "CLAD": "CLAD"}[c["diagnosis"]] for g, c in ch.items()})
    donor = pd.Series({g: c["donorid"] for g, c in ch.items()})
    loc = pd.Series({g: c["lunglocation"] for g, c in ch.items()})
    X = logcpm_qn(C, fh, "GSE213001")
    return X[lab.index], lab, donor, {"location": loc}


def report_only(gse, gpl):
    ch, info, data = read_series_matrix(GEO / f"{gse}_series_matrix.txt.gz")
    if gse == "GSE53845":
        lab = pd.Series({g: ("HC" if c["diagnosis"] == "control" else "IPF") for g, c in ch.items()})
    else:
        lab = pd.Series({g: ("HC" if c["phenotype"] == "healthy" else "IPF") for g, c in ch.items()})
    X = quantile_normalise(collapse(data, load_annot_gds(GEO / f"{gpl}.annot.gz"), fh, gpl), fh, gse)
    return X, lab, None, {}


def unit_matrix(cols, unit):
    """Averaging matrix (samples x units) for donor-level means."""
    u = pd.Index(sorted(set(unit.loc[cols])))
    M = np.zeros((len(cols), len(u)))
    for i, c in enumerate(cols):
        M[i, u.get_loc(unit[c])] = 1
    return M / M.sum(axis=0), u


def score_stratum(name, X, lab, donor, ann, rng):
    lab = lab.dropna()
    X = X[lab.index]
    hc = list(lab.index[lab == "HC"])
    out = pd.DataFrame(index=pd.Index(lab.index, name="sample", dtype=object))
    out["unit"] = lab.index if donor is None else donor.loc[lab.index].values
    out["label"] = lab.values
    for k, s in ann.items():
        out[k] = s.reindex(lab.index).values
    loo_nk = None
    N01[name] = {"genes_present": {}, "n_samples": {k: int(v) for k, v in lab.value_counts().sort_index().items()}}
    for m, genes in MODULES.items():
        z, loo, present = score_module(X, genes, hc, donor=donor)
        N01[name]["genes_present"][m] = [len(present), len(genes)]
        if z is None:
            log(fh, f"  {name}: module {m} unscorable ({len(present)}/{len(genes)} genes)")
            continue
        if m in ("NK_CYTO", "CAP"):
            log(fh, f"  {name}: {m} genes present {len(present)}/{len(genes)}")
        out[m] = z.loc[lab.index].values
        if m == "NK_CYTO":
            loo_nk = loo
    out["NK_LOO"] = loo_nk.reindex(lab.index).values
    out = out.sort_index()
    out.to_csv(RES / "scores" / f"{name}.tsv", sep="\t", float_format="%.10g")
    log(fh, f"  {name}: {lab.value_counts().sort_index().to_dict()}")

    # random-module negative control, on IPF and control units
    keep = list(lab.index[lab.isin(["IPF", "HC"])])
    unit = out["unit"]
    M, units = unit_matrix(keep, unit)
    ul = out.loc[keep].groupby("unit")["label"].first().loc[units]
    ipf = (ul == "IPF").astype(float).values
    nk = out.loc[keep, "NK_CYTO"].values @ M
    excluded = set(MODULES["NK_CYTO"]) | set(MODULES["CAP"])
    pool = np.array(sorted(g for g in X.index if g not in excluded), dtype=object)
    Z = gene_z(X.loc[:, keep], [c for c in keep if lab[c] == "HC"])
    hc_mask = np.array([lab[c] == "HC" for c in keep])
    Zp = Z.loc[pool].values
    b0 = OLS(nk, add_constant(ipf)).fit().params[1]
    rows = []
    for d in range(N_RANDOM):
        idx = rng.choice(len(pool), size=8, replace=False)
        raw = Zp[idx].mean(axis=0)
        mz = (raw - raw[hc_mask].mean()) / raw[hc_mask].std(ddof=1)
        mu = mz @ M
        b = OLS(nk, add_constant(np.column_stack([ipf, mu]))).fit().params[1]
        rows.append({"stratum": name, "draw": d, "coef_unadj": b0, "coef_random": b, "share_explained": 1 - b / b0})
    return rows


rng_master = np.random.default_rng(SEED)
loaders = [
    ("GSE47460-GPL14550", lambda: gse47460("GPL14550")),
    ("GSE47460-GPL6480", lambda: gse47460("GPL6480")),
    ("GSE32537", gse32537),
    ("GSE150910", gse150910),
    ("GSE134692", gse134692),
    ("GSE10667", gse10667),
    ("GSE110147", gse110147),
    ("GSE124685", gse124685),
    ("GSE213001", gse213001),
    ("GSE53845", lambda: report_only("GSE53845", "GPL6480")),
    ("GSE24206", lambda: report_only("GSE24206", "GPL570")),
]
random_rows = []
for name, fn in loaders:
    log(fh, f"=== {name}")
    X, lab, donor, ann = fn()
    if name == "GSE150910":
        inst = ann["inst"]
        subsets = [("full", lab.index), ("LTRC", lab.index[inst == "LTRC"]), ("nonLTRC", lab.index[inst != "LTRC"]),
                   ("PT", lab.index[inst == "PT"]), ("UCSF", lab.index[inst == "UCSF"])]
        for sub, idx in subsets:
            sub_ann = {k: v.loc[idx] for k, v in ann.items()}
            random_rows += score_stratum(f"GSE150910-{sub}", X[idx], lab.loc[idx], None, sub_ann,
                                         np.random.default_rng(rng_master.integers(2 ** 32)))
    else:
        random_rows += score_stratum(name, X, lab, donor, ann, np.random.default_rng(rng_master.integers(2 ** 32)))
pd.DataFrame(random_rows).to_csv(RES / "random_modules.tsv", sep="\t", index=False, float_format="%.10g")
dump(N01, RES / "n01.json")
log(fh, "DONE")
