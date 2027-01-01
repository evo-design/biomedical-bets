"""Step 1: build the cell-line panel, its covariates and split, the gene-effect matrix, and the HAP1 profiles.

Cell lines: DepMap 24Q4 models with CRISPR gene effects and RNA, a lineage and a patient, not fibroblast, non-cancerous,
or engineered, one line per patient (first by model ID), in lineages with at least 9 patients. In each lineage a third
of the patients (rounded) is held out with numpy's default generator seeded at 9013.
Covariates: screen library (Avana, KY, Humagne), mean model efficacy and growth rate (Chronos), median and SD of the
line's gene effects, a proliferation score (mean log2 TPM+1 of PCNA, MKI67, TOP2A, CCNB1, MCM2, MCM6), an
epithelial-mesenchymal score (VIM, ZEB1, ZEB2 minus EPCAM, CDH1), and the median and SD of the line's RNA.
Genes: HGNC protein-coding genes present in both HAP1 Data S8 and DepMap, measured in more than 98% of discovery lines.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (DEP, DL, HOLDOUT_FRAC, MIN_COVERAGE, MIN_PATIENTS, SEED, TAB, depmap_symbols, hap1_profiles,
                    hgnc, read_s8, write_tsv)  # noqa: E402


def main():
    TAB.mkdir(parents=True, exist_ok=True)
    h, _ = hgnc()
    m = pd.read_csv(DEP / "Model.csv", index_col=0)
    x = pd.read_csv(DEP / "CRISPRGeneEffect.csv", index_col=0)
    r = pd.read_csv(DEP / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", index_col=0)
    r.columns = r.columns.str.split(" ").str[0]
    print("gene effects", x.shape, "expression", r.shape, flush=True)

    m = m.loc[x.index.intersection(r.index)].dropna(subset=["OncotreeLineage", "PatientID"])
    m = m[(~m.OncotreeLineage.isin(["Fibroblast", "Non-Cancerous"])) & m.EngineeredModel.isna()]
    m = m.sort_index().drop_duplicates("PatientID")
    m = m[m.groupby("OncotreeLineage").PatientID.transform("size") >= MIN_PATIENTS].copy()
    e = pd.read_csv(DL / "depmap" / "CRISPRInferredModelEfficacy.csv", index_col=0)
    for lib in ["Avana", "KY", "Humagne"]:
        m[lib] = e.filter(regex=lib).notna().any(axis=1).astype(int)
    m["eff"] = e.mean(axis=1)
    m["growth"] = pd.read_csv(DL / "depmap" / "CRISPRInferredModelGrowthRate.csv", index_col=0).mean(axis=1)
    m["med"] = x.median(axis=1)
    m["sd"] = x.std(axis=1)
    m["cycle"] = r[["PCNA", "MKI67", "TOP2A", "CCNB1", "MCM2", "MCM6"]].mean(axis=1)
    m["EMT"] = r[["VIM", "ZEB1", "ZEB2"]].mean(axis=1) - r[["EPCAM", "CDH1"]].mean(axis=1)
    m["rnamed"] = r.median(axis=1)
    m["rnasd"] = r.std(axis=1)
    rng = np.random.default_rng(SEED)
    m["group"] = "discovery"
    for _, t in m.groupby("OncotreeLineage"):
        m.loc[rng.choice(np.asarray(t.index, dtype=object), size=round(len(t) * HOLDOUT_FRAC), replace=False),
              "group"] = "holdout"
    keep = ["PatientID", "OncotreeLineage", "CCLEName", "group"] + ["Avana", "KY", "Humagne", "eff", "growth", "med",
                                                                     "sd", "cycle", "EMT", "rnamed", "rnasd"]
    m = m[keep]
    print("panel", m.group.value_counts().to_dict(), "lineages", m.OncotreeLineage.nunique(), flush=True)

    sym = depmap_symbols(x.columns, h)
    x = x[sym.index].set_axis(sym.values, axis=1)
    g = read_s8()
    k = x.columns.intersection(g.index)
    k = k[x.loc[m.index[m.group == "discovery"], k].notna().mean().to_numpy() > MIN_COVERAGE]
    k = pd.Index(sorted(k))
    u = hap1_profiles(g, k)
    print("genes", len(k), "HAP1 queries", u.shape[0], "screens", g.shape[1], flush=True)

    m.to_pickle(TAB / "panel.pkl")
    x.to_pickle(TAB / "effects.pkl")
    u.to_pickle(TAB / "hap1.pkl")
    pd.Series(k).to_pickle(TAB / "genes.pkl")
    pd.Series(list(g.index)).to_pickle(TAB / "s8_genes.pkl")
    write_tsv(m.reset_index().rename(columns={"index": "ModelID"})[["ModelID", "PatientID", "OncotreeLineage", "group"]]
              .sort_values("ModelID"), "panel_split.tsv")
    counts = pd.DataFrame({"item": ["lines_all", "panel_lines", "discovery_lines", "holdout_lines", "lineages",
                                    "genes", "hap1_queries", "hap1_screens", "s8_genes"],
                           "value": [len(x), len(m), int((m.group == "discovery").sum()),
                                     int((m.group == "holdout").sum()), m.OncotreeLineage.nunique(), len(k),
                                     u.shape[0], g.shape[1], len(g)]})
    write_tsv(counts, "counts.tsv")


if __name__ == "__main__":
    main()
