"""Shared paths and loaders for the csf-coupling-genetics analysis."""
import sys
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import REPO, DATA  # noqa: E402

SLUG = "csf-coupling-genetics"
DL = DATA / SLUG / "dl"
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
COHORTS = ["Stanford", "Knight", "GNPC"]          # Farinas et al. 2025 cohorts (Knight = Knight-ADRC)
COHORT_LABEL = {"Stanford": "Stanford", "Knight": "Knight-ADRC", "GNPC": "GNPC"}


def need(path):
    path = Path(path)
    if not path.exists() or path.stat().st_size == 0:
        raise FileNotFoundError(f"missing input {path}; run analysis/{SLUG}/fetch_data.sh")
    return path


def farinas():
    """One row per SomaScan assay: annotation (ST2) joined to paired plasma-CSF Pearson r (ST3)."""
    f = need(DL / "farinas2025_MOESM3.xlsx")
    meta = pd.read_excel(f, sheet_name="ST2", dtype={"SeqId": str})
    cor = pd.read_excel(f, sheet_name="ST3")
    d = meta.merge(cor, on="Somamer", validate="one_to_one")
    d = d.rename(columns={"Stanford_Pearson_r": "Stanford", "Knight_Pearson_r": "Knight", "GNPC_Pearson_r": "GNPC"})
    if len(d) != 2304:
        raise ValueError(f"expected 2,304 Farinas assays, found {len(d)}")
    return d.sort_values("SeqId").reset_index(drop=True)


def puerta_table29():
    """Supplementary Table 29 of Puerta et al.: CSF cis-pQTL lead variants (discovery) with the same variant's effect in
    the WashU plasma replication cohort (replication A). Columns are located by position after 'protVariantPair'."""
    wb = openpyxl.load_workbook(need(DL / "puerta2026_media-2.xlsx"), read_only=True, data_only=True)
    rows = list(wb["Supplementary Table 29"].iter_rows(values_only=True))
    hdr = list(rows[2])
    i = hdr.index("protVariantPair")
    exp = ["A1", "A2", "A1_FREQ", "OBS_CT", "BETA", "SE", "T_STAT", "P"]
    if hdr[i + 1:i + 9] != exp:
        raise ValueError(f"unexpected replication A header {hdr[i + 1:i + 9]}")
    recs = []
    for r in rows[3:]:
        if r[3] is None:
            continue
        d = dict(zip(hdr[:i + 1], r[:i + 1]))
        d.update(dict(zip(["pA1", "pA2", "pFREQ", "pN", "pBETA", "pSE", "pT", "pP"], r[i + 1:i + 9])))
        recs.append(d)
    t = pd.DataFrame(recs)
    for c in ["A1_FREQ", "OBS_CT", "BETA", "SE", "T_STAT", "pFREQ", "pN", "pBETA", "pSE", "pT"]:
        t[c] = pd.to_numeric(t[c], errors="coerce")
    t["SeqId"] = t["SeqId"].astype(str)
    return t


def suhre_st9():
    """Suhre et al. 2025 ST9: strongest deCODE SomaScan cis-pQTLs looked up in plasma mass spectrometry (Tarkin)."""
    wb = openpyxl.load_workbook(need(DL / "suhre2025_MOESM10.xlsx"), read_only=True, data_only=True)
    rows = list(wb["ST9"].iter_rows(values_only=True))
    hi = next(k for k, r in enumerate(rows) if r and r[0] == "Rank")
    d = pd.DataFrame(rows[hi + 1:], columns=[str(c) for c in rows[hi]])
    d = d[d["SeqId"].notna()].copy()
    for c in ["MAF (%)", "BETA", "variance expl (var.)", "log10(p)", "Tarkin.PROTanno.BETA", "Tarkin.PROTanno.SE",
              "Tarkin.PROTanno.P", "Tarkin.EAF", "Tarkin.PepScore"]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    return d.rename(columns={"gene  (prot.)": "gene"})


def write_tsv(df, name):
    RES.mkdir(parents=True, exist_ok=True)
    df.to_csv(RES / name, sep="\t", index=False, float_format="%.6g")
