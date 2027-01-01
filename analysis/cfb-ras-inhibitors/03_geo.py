#!/usr/bin/env python3
"""CFB in three public bulk RNA-seq experiments of KRAS-mutant cancer cell lines treated with RAS-pathway inhibitors.

GSE110397 (Ruscetti et al. 2018): three pancreatic and three lung KRAS-mutant lines, 8 days of vehicle, trametinib
  25 nM, palbociclib 500 nM, or both; two replicates per arm; FPKM tables. Sample labels (line, treatment) come from
  the GEO series matrix, matched to FPKM columns through !Sample_description.
GSE201412 (Hallin et al. 2022): five KRAS-G12D lines in vitro, MRTX1133 100 nM for 3 h or 24 h against 24 h DMSO,
  three replicates per arm; raw read counts converted to counts per million (CPM).
GSE303051 (Bulle et al. 2026): five pancreatic cancer lines, prolonged KRAS inhibitor (G12D or G12C inhibitor)
  against vehicle, three replicates per arm; per-sample featureCounts files converted to CPM.

Fold changes are log2((mean drug + pc) / (mean control + pc)) with pc = 0.1 FPKM or CPM (1 as a sensitivity check);
per-line tests are Welch t-tests on log2(value + pc). Writes results/geo_*.tsv and results/numbers_geo.json.
"""
import gzip
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
RES = A / "results"
DL = DATA / "cfb-ras-inhibitors" / "dl"
GENES = ["CFB", "DUSP6", "CD55", "C3"]
PC = 0.1


def series_matrix(path):
    rows = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("!Sample_"):
                k, *v = line.rstrip("\r\n").split("\t")
                rows.setdefault(k, []).append([x.strip().strip('"').strip() for x in v])
    return rows


def lfc(drug, ctrl, pc=PC):
    return float(np.log2((np.mean(drug) + pc) / (np.mean(ctrl) + pc)))


def welch(drug, ctrl, pc=PC):
    return float(stats.ttest_ind(np.log2(np.asarray(drug) + pc), np.log2(np.asarray(ctrl) + pc), equal_var=False).pvalue)


def gse110397():
    sm = series_matrix(DL / "geo" / "GSE110397-GPL16791_series_matrix.txt.gz")
    ch = sm["!Sample_characteristics_ch1"]
    lab = pd.DataFrame({"gsm": sm["!Sample_geo_accession"][0],
                        "line": [x.replace("cell line: ", "") for x in ch[0]],
                        "trt": [x.replace("treatment: ", "") for x in ch[1]],
                        "col": sm["!Sample_description"][1]})
    long = []
    for fn, tissue in [("GSE110397_PDAC_FPKM.txt.gz", "pancreas"), ("GSE110397_NSCLC_FPKM.txt.gz", "lung")]:
        df = pd.read_csv(DL / "geo" / fn, sep="\t", low_memory=False)
        sub = df[df["external_gene_name"].isin(GENES)]
        if sub["external_gene_name"].duplicated().any() or len(sub) != len(GENES):
            raise RuntimeError(f"gene rows not unique in {fn}")
        sub = sub.set_index("external_gene_name")
        hit = lab[lab["col"].isin(df.columns)]
        if len(hit) != 24:
            raise RuntimeError(f"expected 24 labelled columns in {fn}, found {len(hit)}")
        for _, r in hit.iterrows():
            for g in GENES:
                long.append({"tissue": tissue, "line": r["line"], "trt": r["trt"], "gsm": r["gsm"], "gene": g,
                             "fpkm": float(sub.loc[g, r["col"]])})
    long = pd.DataFrame(long).sort_values(["tissue", "line", "trt", "gsm", "gene"])
    long.to_csv(RES / "geo_gse110397_long.tsv", sep="\t", index=False)
    rows = []
    for (tissue, line), d in long[long.gene == "CFB"].groupby(["tissue", "line"]):
        v = {t: d.loc[d.trt == t, "fpkm"].to_numpy() for t in ["Vehicle", "Trametinib", "Palbociclib", "Combination"]}
        dus = long[(long.gene == "DUSP6") & (long.line == line)]
        dv = {t: dus.loc[dus.trt == t, "fpkm"].to_numpy() for t in ["Vehicle", "Trametinib"]}
        rows.append({"tissue": tissue, "line": line, "n_rep": len(v["Vehicle"]),
                     "veh": v["Vehicle"].mean(), "tram": v["Trametinib"].mean(), "palbo": v["Palbociclib"].mean(),
                     "combo": v["Combination"].mean(),
                     "lfc_tram": lfc(v["Trametinib"], v["Vehicle"]), "lfc_tram_pc1": lfc(v["Trametinib"], v["Vehicle"], 1.0),
                     "lfc_palbo": lfc(v["Palbociclib"], v["Vehicle"]),
                     "lfc_combo": lfc(v["Combination"], v["Vehicle"]),
                     "dusp6_lfc_tram": lfc(dv["Trametinib"], dv["Vehicle"])})
    t = pd.DataFrame(rows).sort_values(["tissue", "line"], ascending=[False, True])
    t.to_csv(RES / "geo_gse110397_cfb.tsv", sep="\t", index=False, float_format="%.6g")
    return t


def gse201412():
    sm = series_matrix(DL / "geo" / "GSE201412_series_matrix.txt.gz")
    meta = pd.DataFrame({"title": sm["!Sample_title"][0], "source": sm["!Sample_source_name_ch1"][0]})
    meta["code"] = meta["title"].str.extract(r"\[([^\]]+)\]")[0]
    cnt = pd.read_csv(DL / "geo" / "GSE201412_expression_read_counts.csv.gz", low_memory=False)
    scols = [c for c in cnt.columns if c in set(meta["code"])]
    other = [c for c in cnt.columns if c not in set(meta["code"])]
    if sorted(scols) != sorted(meta["code"]) or not set(other) <= {
            "Gene_stable_ID", "Gene_name", "Gene_type", "Gene_description", "Chromosomescaffold_name",
            "Gene_start_bp", "Gene_end_bp", "Strand", "NCBI_gene_ID"}:
        raise RuntimeError(f"GSE201412 count columns do not match the series-matrix sample codes: {other}")
    X = cnt[scols].astype(float)
    cpm = X / X.sum(axis=0) * 1e6
    rowsel = cnt["Gene_name"].isin(GENES)
    sub = cpm[rowsel].groupby(cnt.loc[rowsel, "Gene_name"]).sum()
    iv = meta[meta.source != "xenograft"].copy()
    iv["line"] = iv["title"].str.split("_").str[0].str.upper().replace({"ASPC1": "AsPC-1", "SNU1033": "SNU-1033",
                                                                         "A427": "A-427"})
    iv["arm"] = np.where(iv["title"].str.contains("DMSO"), "DMSO", np.where(iv["title"].str.contains("_3h_"), "3h", "24h"))
    rows = []
    for line, d in iv.groupby("line"):
        v = {a: sub.loc["CFB", d.loc[d.arm == a, "code"]].to_numpy() for a in ["DMSO", "3h", "24h"]}
        du = {a: sub.loc["DUSP6", d.loc[d.arm == a, "code"]].to_numpy() for a in ["DMSO", "24h"]}
        rows.append({"line": line, "n_dmso": len(v["DMSO"]), "n_24h": len(v["24h"]),
                     "cpm_dmso": v["DMSO"].mean(), "cpm_3h": v["3h"].mean(), "cpm_24h": v["24h"].mean(),
                     "lfc_3h": lfc(v["3h"], v["DMSO"]), "lfc_24h": lfc(v["24h"], v["DMSO"]),
                     "p_24h": welch(v["24h"], v["DMSO"]), "dusp6_lfc_24h": lfc(du["24h"], du["DMSO"])})
    t = pd.DataFrame(rows).sort_values("lfc_24h", ascending=False)
    t.to_csv(RES / "geo_gse201412_invitro.tsv", sep="\t", index=False, float_format="%.6g")
    return t


def gse303051():
    sm = series_matrix(DL / "gse303051" / "GSE303051_series_matrix.txt.gz")
    files = [Path(u).name for u in sm["!Sample_supplementary_file_1"][0]]
    meta = pd.DataFrame({"title": sm["!Sample_title"][0], "line": sm["!Sample_source_name_ch1"][0],
                         "treated": [x.replace("treatment: ", "") for x in sm["!Sample_characteristics_ch1"][3]],
                         "genotype": [x.replace("genotype: ", "") for x in sm["!Sample_characteristics_ch1"][2]],
                         "file": files})
    gm = pd.read_parquet(DL / "tahoe" / "gene_metadata.parquet")
    ens = {s: e for s, e in zip(gm["gene_symbol"], gm["ensembl_id"]) if s in GENES}
    rows = []
    for _, r in meta.iterrows():
        df = pd.read_csv(DL / "gse303051" / r["file"], sep="\t", comment="#", usecols=["Feature", "Count"])
        lib = df["Count"].sum()
        rec = {"title": r["title"].strip(), "line": r["line"], "treated": r["treated"], "genotype": r["genotype"],
               "lib": int(lib)}
        for g in GENES:
            v = df.loc[df["Feature"] == ens[g], "Count"]
            if len(v) != 1:
                raise RuntimeError(f"{g} ({ens[g]}) not found once in {r['file']}")
            rec[g] = float(v.iloc[0]) / lib * 1e6
        rows.append(rec)
    s = pd.DataFrame(rows)
    s.to_csv(RES / "geo_gse303051_samples.tsv", sep="\t", index=False, float_format="%.6g")
    out = []
    for line, d in s.groupby("line"):
        veh, trt = d[d.treated == "No"], d[d.treated == "YES"]
        drug = re.sub(r"_\d$", "", trt["title"].iloc[0].split("_", 1)[1] if "_" in trt["title"].iloc[0] else "")
        out.append({"line": line, "genotype": d["genotype"].iloc[0], "drug_label": drug.split("_")[-1],
                    "n_veh": len(veh), "n_trt": len(trt), "cpm_veh": veh["CFB"].mean(), "cpm_trt": trt["CFB"].mean(),
                    "lfc": lfc(trt["CFB"], veh["CFB"]), "p": welch(trt["CFB"], veh["CFB"]),
                    "dusp6_lfc": lfc(trt["DUSP6"], veh["DUSP6"])})
    t = pd.DataFrame(out).sort_values("lfc", ascending=False)
    t.to_csv(RES / "geo_gse303051_cfb.tsv", sep="\t", index=False, float_format="%.6g")
    return t


def main():
    RES.mkdir(exist_ok=True)
    a, b, c = gse110397(), gse201412(), gse303051()
    N = {}
    for _, r in a.iterrows():
        k = r["line"].replace("-", "").replace(" ", "")
        N[f"gse110397_{k}_veh"] = r["veh"]
        N[f"gse110397_{k}_tram"] = r["tram"]
        N[f"gse110397_{k}_palbo"] = r["palbo"]
        N[f"gse110397_{k}_lfc_tram"] = r["lfc_tram"]
        N[f"gse110397_{k}_lfc_palbo"] = r["lfc_palbo"]
        N[f"gse110397_{k}_dusp6_lfc_tram"] = r["dusp6_lfc_tram"]
    N["gse110397_n_lines"] = int(len(a))
    N["gse110397_n_up_tram"] = int((a["lfc_tram"] > 0).sum())
    N["gse110397_median_lfc_tram"] = float(a["lfc_tram"].median())
    N["gse110397_median_lfc_tram_pc1"] = float(a["lfc_tram_pc1"].median())
    N["gse110397_wilcoxon_p_tram"] = float(stats.wilcoxon(a["lfc_tram"]).pvalue)
    N["gse110397_n_up_palbo"] = int((a["lfc_palbo"] > 0).sum())
    N["gse110397_median_lfc_palbo"] = float(a["lfc_palbo"].median())
    N["gse110397_n_palbo_below_tram"] = int((a["palbo"] < a["tram"]).sum())
    N["gse110397_n_dusp6_down_tram"] = int((a["dusp6_lfc_tram"] < 0).sum())
    pdac = a[a.tissue == "pancreas"]
    N["gse110397_pdac_n_palbo_below_tram"] = int((pdac["palbo"] < pdac["tram"]).sum())
    for _, r in b.iterrows():
        k = r["line"].replace("-", "")
        N[f"gse201412_{k}_cpm_dmso"] = r["cpm_dmso"]
        N[f"gse201412_{k}_cpm_3h"] = r["cpm_3h"]
        N[f"gse201412_{k}_cpm_24h"] = r["cpm_24h"]
        N[f"gse201412_{k}_lfc_24h"] = r["lfc_24h"]
        N[f"gse201412_{k}_p_24h"] = r["p_24h"]
    N["gse201412_n_lines"] = int(len(b))
    N["gse201412_n_up_24h"] = int((b["lfc_24h"] > 0.2).sum())
    for _, r in c.iterrows():
        k = r["line"].replace("-", "").replace(" ", "")
        N[f"gse303051_{k}_lfc"] = r["lfc"]
        N[f"gse303051_{k}_cpm_veh"] = r["cpm_veh"]
        N[f"gse303051_{k}_cpm_trt"] = r["cpm_trt"]
        N[f"gse303051_{k}_p"] = r["p"]
    N["gse303051_n_lines"] = int(len(c))
    N["gse303051_n_up"] = int((c["lfc"] > 0.2).sum())
    N["gse303051_median_lfc"] = float(c["lfc"].median())
    N["gse303051_min_dusp6_drop"] = float(-c["dusp6_lfc"].max())
    (RES / "numbers_geo.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
    pd.set_option("display.width", 220)
    print(a.round(3).to_string(index=False))
    print(b.round(3).to_string(index=False))
    print(c.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
