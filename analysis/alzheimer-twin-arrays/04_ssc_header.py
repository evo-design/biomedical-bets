#!/usr/bin/env python3
"""Step 4 (follow-up): does the deposited VALUE of the systemic sclerosis skin series GSE76885 run the way its header says?

The sample header defines VALUE as log2 of green over red (Cy3 over Cy5), "representing test/reference", with the skin
biopsy on Cy3 and Universal Human Reference RNA on Cy5. From 12 raw GenePix files and one Stanford Microarray Database
export, VALUE is compared with the raw log2(Cy3/Cy5) of background-subtracted median intensities. Epidermal keratins
and cornified-envelope genes, which skin expresses far above a cell-line reference, show which way each column runs.
Across all deposited samples, the median VALUE of the epidermal-marker probes is taken per sample, and seven genes
reported to rise in SSc skin are compared between baseline SSc and control biopsies (Cohen's d).

Writes results/ssc_raw_vs_value.tsv, results/ssc_samples.tsv, results/ssc_direction.tsv, results/ssc_summary.json.
"""
import gzip
import io
import json
import re

import numpy as np
import pandas as pd

from common import DL, GEO, RES, read_annot, read_series_matrix

RAW = DL / "gse76885" / "raw"
EPI = ["KRT1", "KRT10", "KRT2", "LOR", "FLG", "KRT14", "KRT5"]
SSC_UP = ["COL1A1", "COMP", "THBS1", "SFRP4", "CTHRC1", "MX1", "IFI44L"]

ann = read_annot(GEO / "GPL6480.annot.gz")
sym = dict(zip(ann["ID"], ann["Gene symbol"]))
expr, md, series = read_series_matrix(GEO / "GSE76885_series_matrix.txt.gz")
dis = md["ch1|disease state"]
title = md["Sample_title"]

# header of the deposited sample table
hdr = open(DL / "gse76885" / "GSM2039774_full.txt", encoding="utf8", errors="replace").read().splitlines()
value_def = [line for line in hdr if line.startswith("#VALUE")][0].split("=", 1)[1].strip()
field = {k: [line.split("=", 1)[1].strip() for line in hdr if line.startswith(f"!Sample_{k} ")][0]
         for k in ("label_ch1", "label_ch2", "source_name_ch1", "source_name_ch2", "last_update_date")}


def read_gpr(fn):
    with gzip.open(fn, "rt", errors="replace") as fh:
        lines = fh.readlines()
    i = [k for k, line in enumerate(lines) if line.startswith('"Block"')][0]
    df = pd.read_csv(io.StringIO("".join(lines[i:])), sep="\t")
    df = df[df["ID"].astype(str).str.startswith("A_")]
    red = (df["F635 Median"] - df["B635"]).clip(lower=1)
    green = (df["F532 Median"] - df["B532"]).clip(lower=1)
    out = pd.DataFrame({"ID": df["ID"].values, "log2GR": np.log2(green / red).values, "flag": df["Flags"].values})
    return out[out.flag >= 0].groupby("ID").mean(numeric_only=True)


rows = []
for fn in sorted(RAW.glob("GSM*.gpr.gz")):
    gsm = fn.name.split("_")[0]
    g = read_gpr(fn)
    v = expr[gsm].dropna()
    common = g.index.intersection(v.index)
    epi = [p for p in common if sym.get(p) in EPI]
    rows.append({"gsm": gsm, "file_type": "GenePix", "disease": dis[gsm], "n_probes": len(common),
                 "r_value_vs_raw_log2_cy3_cy5": round(float(np.corrcoef(v.loc[common], g.loc[common, "log2GR"])[0, 1]), 4),
                 "epi_raw_log2_cy3_cy5": round(float(g.loc[epi, "log2GR"].median()), 2),
                 "epi_value": round(float(v.loc[epi].median()), 2), "n_epi_probes": len(epi)})
for fn in sorted(RAW.glob("GSM*.txt.gz")):
    gsm = fn.name.split("_")[0]
    with gzip.open(fn, "rt", errors="replace") as fh:
        h = fh.readline().rstrip("\n").split("\t")
    d = pd.read_csv(fn, sep="\t", header=None, skiprows=1, quoting=3, low_memory=False).iloc[:, :len(h)]
    seen = {}
    cols = []
    for c in h:
        cols.append(c if c not in seen else f"{c}.{seen[c]}")
        seen[c] = seen.get(c, 0) + 1
    d.columns = cols
    namecol = [c for c in d.columns if c.startswith("NAME")][-1]
    pid = d[namecol].astype(str).str.replace("AGI_HUM1_OLIGO_", "", regex=False)
    num = lambda c: pd.to_numeric(d[c], errors="coerce")  # noqa: E731
    ch1 = (num("CH1I_MEDIAN") - num("CH1B_MEDIAN")).clip(lower=1)
    ch2 = (num("CH2I_MEDIAN") - num("CH2B_MEDIAN")).clip(lower=1)
    s = pd.DataFrame({"ID": pid, "raw": np.log2(ch1 / ch2), "lr2n": num("LOG_RAT2N_MEAN")}).groupby("ID").mean()
    v = expr[gsm].dropna()
    common = s.index.intersection(v.index)
    epi = [p for p in common if sym.get(p) in EPI]
    ok = s.loc[common, "lr2n"].notna()
    rows.append({"gsm": gsm, "file_type": "SMD export", "disease": dis[gsm], "n_probes": len(common),
                 "r_value_vs_raw_log2_cy3_cy5": round(float(np.corrcoef(v.loc[common], s.loc[common, "raw"])[0, 1]), 4),
                 "epi_raw_log2_cy3_cy5": round(float(s.loc[epi, "raw"].median()), 2),
                 "epi_value": round(float(v.loc[epi].median()), 2), "n_epi_probes": len(epi),
                 "r_value_vs_file_LOG_RAT2N_MEAN": round(float(np.corrcoef(v.loc[common][ok], s.loc[common, "lr2n"][ok])[0, 1]), 4)})
raw = pd.DataFrame(rows)
raw.to_csv(RES / "ssc_raw_vs_value.tsv", sep="\t", index=False)
print(raw.to_string())

epi_ids = [p for p in expr.index if sym.get(p) in EPI]
per = expr.loc[epi_ids].median(axis=0)
smp = pd.DataFrame({"gsm": per.index, "disease": dis.loc[per.index].values, "epi_value_median": per.round(3).values})
smp.to_csv(RES / "ssc_samples.tsv", sep="\t", index=False)

ctrl = list(dis[dis == "normal control"].index)
ssc = list(dis[dis == "SSc patient"].index)
base = [g for g in ssc if re.search("base", title[g], re.I)]


def cohen(x, a, b):
    a, b = x[a].dropna(), x[b].dropna()
    sd = np.sqrt(((len(a) - 1) * a.var() + (len(b) - 1) * b.var()) / (len(a) + len(b) - 2))
    return float((a.mean() - b.mean()) / sd)


out = []
for gname in SSC_UP:
    ps = [p for p in expr.index if sym.get(p) == gname]
    x = expr.loc[ps].mean(axis=0)
    out.append({"gene": gname, "n_probes": len(ps), "d_baseline_ssc_vs_control": round(cohen(x, base, ctrl), 2),
                "d_all_ssc_vs_control": round(cohen(x, ssc, ctrl), 2)})
dr = pd.DataFrame(out)
dr.to_csv(RES / "ssc_direction.tsv", sep="\t", index=False)
print(dr.to_string())

gpr = raw[raw.file_type == "GenePix"]
smd = raw[raw.file_type == "SMD export"].iloc[0]
summary = {
    "value_definition_in_header": value_def, **{f"header_{k}": v for k, v in field.items()},
    "series_last_update_date": series.get("Series_last_update_date", [""])[0],
    "n_samples": int(expr.shape[1]), "n_control": len(ctrl), "n_ssc": len(ssc), "n_ssc_baseline": len(base),
    "n_gpr_files": int(len(gpr)), "n_gpr_control": int((gpr.disease == "normal control").sum()),
    "gpr_r_min": float(gpr.r_value_vs_raw_log2_cy3_cy5.min()), "gpr_r_max": float(gpr.r_value_vs_raw_log2_cy3_cy5.max()),
    "gpr_epi_raw_min": float(gpr.epi_raw_log2_cy3_cy5.min()), "gpr_epi_raw_max": float(gpr.epi_raw_log2_cy3_cy5.max()),
    "gpr_epi_value_min": float(gpr.epi_value.min()), "gpr_epi_value_max": float(gpr.epi_value.max()),
    "smd_r_raw": float(smd.r_value_vs_raw_log2_cy3_cy5), "smd_r_log_rat2n": float(smd.r_value_vs_file_LOG_RAT2N_MEAN),
    "n_epi_probes_matrix": len(epi_ids),
    "samples_epi_value_below_0": int((per < 0).sum()), "samples_epi_value_max": round(float(per.max()), 2),
    "ssc_up_lower_in_baseline_ssc": int((dr.d_baseline_ssc_vs_control < 0).sum()),
    "ssc_up_d_min": float(dr.d_baseline_ssc_vs_control.min()), "ssc_up_d_max": float(dr.d_baseline_ssc_vs_control.max()),
}
json.dump(summary, open(RES / "ssc_summary.json", "w"), indent=1, sort_keys=True)
print(json.dumps(summary, indent=1))
