"""Reduce the public inputs to small per-dataset tables (samples x genes, plus covariates) for the genes this bet
uses: ASCL1, two calibration genes (SST and GFAP), and seven three-gene cell-class marker panels.

Reads DATA/ascl1-aging-cortex/raw/ (written by fetch_data.sh) and writes DATA/ascl1-aging-cortex/extract/.
Published per-gene statistics (Frohlich et al. 2024 Tables S6, S9, and S10; Jeffries et al. 2025 Table S11; PsychAD
Supplementary Data 4 and 7) are reduced to the rows of these genes. Run through 02_compute.sbatch (a few minutes).
"""
import csv
import gzip
import io
import sys
import tarfile
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "ascl1-aging-cortex"
RAW = DATA / SLUG / "raw"
OUT = DATA / SLUG / "extract"
OUT.mkdir(parents=True, exist_ok=True)

TARGETS = ["ASCL1", "SST", "GFAP"]
MARKERS = dict(ex="SLC17A7 SATB2 CAMK2A", inh="GAD1 GAD2 SLC32A1", astro="SLC1A3 AQP4 ALDH1L1",
               oligo="MOBP MOG PLP1", opc="PDGFRA VCAN CSPG4", micro="C1QA AIF1 TYROBP", vascular="FLT1 VWF EMCN")
GENES = sorted(set(TARGETS) | {g for v in MARKERS.values() for g in v.split()})
STAT_GENES = ["ASCL1"]


def series_meta(path):
    """Per-sample GEO series-matrix fields; characteristics parsed as key: value."""
    rows, chars = {}, []
    with gzip.open(path, "rt", errors="ignore") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                r = next(csv.reader([line.rstrip("\n")], delimiter="\t"))
                if r[0] == "!Sample_characteristics_ch1":
                    chars.append(r[1:])
                else:
                    rows.setdefault(r[0], r[1:])
    n = len(rows["!Sample_geo_accession"])
    meta = pd.DataFrame({"gsm": rows["!Sample_geo_accession"], "title": rows.get("!Sample_title", [""] * n),
                         "source": rows.get("!Sample_source_name_ch1", [""] * n)})
    for row in chars:
        for i, s in enumerate(row):
            if ":" in s:
                k, v = s.split(":", 1)
                meta.loc[i, k.strip().lower()] = v.strip()
    return meta


def series_matrix(path):
    with gzip.open(path, "rt", errors="ignore") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
        x = pd.read_csv(f, sep="\t", index_col=0, comment="!", low_memory=False)
    x.index = x.index.astype(str)
    return x.apply(pd.to_numeric, errors="coerce")


def annot(path):
    """Probe or transcript-cluster ID -> gene symbol from a GEO .annot.gz (IDs with several symbols are dropped)."""
    out = {}
    with gzip.open(path, "rt", errors="ignore") as f:
        hdr = None
        for line in f:
            if hdr is None:
                if line.startswith("ID\t"):
                    hdr = line.rstrip("\n").split("\t")
                    gi = hdr.index("Gene symbol")
                continue
            if line.startswith("!"):
                continue
            v = line.rstrip("\n").split("\t")
            if len(v) > gi and v[gi] and "///" not in v[gi]:
                out[v[0]] = v[gi]
    return out


def collapse(x, amap):
    """Mean over the probes of each gene, on the scale supplied; returns samples x genes."""
    ids = [i for i in x.index if amap.get(i) in GENES]
    y = x.loc[ids].copy()
    y.index = [amap[i] for i in ids]
    return y.groupby(level=0).mean().T


def braincloud():
    meta = series_meta(RAW / "GSE30272_series_matrix.txt.gz")
    amap = {}
    with gzip.open(RAW / "GPL4611_family.soft.gz", "rt", errors="ignore") as f:
        on, hdr = False, None
        for line in f:
            if line.startswith("!platform_table_begin"):
                on = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if not on:
                continue
            v = line.rstrip("\n").split("\t")
            if hdr is None:
                hdr = v
                gi = hdr.index("Gene_Symbol")
                continue
            if len(v) > gi and v[gi] and "///" not in v[gi]:
                amap[v[0]] = v[gi]
    xc = pd.read_csv(RAW / "GSE30272_ExprsMtxCleanedN269_31SVN.txt.gz", sep="\t", index_col=0)
    xc.index = xc.index.astype(str)
    y = collapse(xc, amap)
    m = meta.set_index("title")
    cols = ["age", "sex", "array batch", "postmortem interval (pmi)", "rna integrity number (rin)"]
    y = y.join(m[cols])
    y.index.name = "sample"
    y.sort_index().to_csv(OUT / "braincloud.tsv", sep="\t")
    # per-probe values of the target, for the probe-agreement check
    pr = xc.loc[sorted(i for i in xc.index if amap.get(i) in STAT_GENES)].T
    pr.columns = [f"{amap[c]}|{c}" for c in pr.columns]
    pr = pr.join(m[["age", "sex"]])
    pr.index.name = "sample"
    pr.sort_index().to_csv(OUT / "braincloud_probes.tsv", sep="\t")
    print("braincloud", y.shape, "probes", list(pr.columns[:-2]), flush=True)


def gtex():
    sa = pd.read_csv(RAW / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", low_memory=False)
    sa = sa[sa.SMTSD.isin(["Brain - Cortex", "Brain - Frontal Cortex (BA9)"])].copy()
    sa["SUBJID"] = sa.SAMPID.str.split("-").str[:2].str.join("-")
    sp = pd.read_csv(RAW / "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", sep="\t")
    sa = sa.merge(sp, on="SUBJID", how="left")
    want = set(sa.SAMPID)
    out = {}
    with gzip.open(RAW / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz", "rt") as f:
        f.readline()
        f.readline()
        hdr = f.readline().rstrip("\n").split("\t")
        idx = [i for i, h in enumerate(hdr) if h in want]
        cols = [hdr[i] for i in idx]
        for line in f:
            p = line.split("\t", 2)
            if p[1] in GENES:
                if p[1] in out:
                    raise ValueError(f"duplicated GTEx symbol {p[1]}")
                v = line.rstrip("\n").split("\t")
                out[p[1]] = [float(v[i]) for i in idx]
    x = pd.DataFrame(out, index=cols)
    x = x.join(sa.set_index("SAMPID")[["SMTSD", "SMRIN", "SMTSISCH", "AGE", "SEX", "DTHHRDY"]])
    x.index.name = "sample"
    x.sort_index().to_csv(OUT / "gtex_brain.tsv", sep="\t")
    print("gtex", x.shape, flush=True)


def geo570(name):
    path = RAW / f"{name.upper()}_series_matrix.txt.gz"
    meta = series_meta(path)
    y = collapse(series_matrix(path), annot(RAW / "GPL570.annot.gz"))
    y = y.join(meta.set_index("gsm"))
    y.index.name = "sample"
    y.sort_index().to_csv(OUT / f"{name}.tsv", sep="\t")
    print(name, y.shape, flush=True)


def gse71620():
    path = RAW / "GSE71620_series_matrix.txt.gz"
    meta = series_meta(path)
    y = collapse(series_matrix(path), annot(RAW / "GPL11532.annot.gz"))
    y = y.join(meta.set_index("gsm"))
    y.index.name = "sample"
    y.sort_index().to_csv(OUT / "gse71620.tsv", sep="\t")
    print("gse71620", y.shape, flush=True)


def ukbec():
    """GSE60862: for each gene, the transcript cluster with a single assigned symbol and the most probes."""
    best = {}
    with gzip.open(RAW / "GPL5175_platform.soft.gz", "rt", encoding="latin1") as f:
        on = False
        for line in f:
            if line.startswith("!platform_table_begin"):
                hdr = f.readline().rstrip("\n").split("\t")
                gi, ti = hdr.index("gene_assignment"), hdr.index("total_probes")
                on = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if not on:
                continue
            r = line.rstrip("\n").split("\t")
            if len(r) <= gi or r[gi] in ("", "---"):
                continue
            syms = {s.split(" // ")[1].strip() for s in r[gi].split(" /// ") if s.count(" // ") >= 1}
            if len(syms) == 1:
                s = syms.pop()
                if s in GENES:
                    n = int(r[ti] or 0)
                    best.setdefault(s, []).append((n, r[0]))
    path = RAW / "GSE60862_series_matrix.txt.gz"
    meta = series_meta(path)
    x = series_matrix(path)
    chosen = {}
    for s, lst in best.items():
        lst = sorted([c for c in lst if c[1] in x.index], key=lambda c: (-c[0], c[1]))
        if lst:
            chosen[s] = lst[0][1]
    y = pd.DataFrame({s: x.loc[i] for s, i in sorted(chosen.items())})
    y = y.join(meta.set_index("gsm"))
    y.index.name = "sample"
    y.sort_index().to_csv(OUT / "ukbec.tsv", sep="\t")
    print("ukbec", y.shape, "clusters", {s: chosen[s] for s in TARGETS if s in chosen}, flush=True)


def brainspan():
    with zipfile.ZipFile(RAW / "BrainSpan_genes_matrix_csv.zip") as z:
        rows = pd.read_csv(z.open("rows_metadata.csv"))
        cm = pd.read_csv(z.open("columns_metadata.csv"))
        keep = dict(zip(rows.loc[rows.gene_symbol.isin(GENES), "row_num"], rows.loc[rows.gene_symbol.isin(GENES), "gene_symbol"]))
        data = {}
        with z.open("expression_matrix.csv") as f:
            for line in io.TextIOWrapper(f):
                p = line.split(",", 1)
                rn = int(p[0])
                if rn in keep:
                    key = keep[rn] if keep[rn] not in data else f"{keep[rn]}|{rn}"
                    data[key] = [float(v) for v in line.rstrip("\n").split(",")[1:]]
    x = pd.DataFrame(data)
    x.index = cm.column_num.values
    x = x.join(cm.set_index("column_num"))
    x.index.name = "column_num"
    x.to_csv(OUT / "brainspan.tsv", sep="\t")
    print("brainspan", x.shape, flush=True)


def jeffries():
    info = pd.read_excel(RAW / "sample_information.xlsx", sheet_name=0)
    info["donor"] = info["Case ID"].astype(str).str.replace("09-50", "950")
    info.to_csv(OUT / "jeffries_info.tsv", sep="\t", index=False)
    classes = ["ext", "inb", "ast", "opc", "oli", "micro", "endo"]
    with tarfile.open(RAW / "pfc.clean.cpm.tar.gz") as t:
        for m in t:
            if not m.name.endswith(".txt"):
                continue
            cls = m.name.split("_unlog.")[1][:-4]
            if cls not in classes:
                continue
            x = pd.read_csv(t.extractfile(m), sep="\t", index_col=0)
            x.columns = x.columns.astype(str)
            tot = x.sum(axis=0)
            sub = x.loc[[g for g in GENES if g in x.index]]
            sub.loc["__column_total"] = tot
            sub.to_csv(OUT / f"jeff_{cls}.tsv", sep="\t")
            print("jeffries", cls, x.shape, flush=True)
    # Supplementary Table S11 (gene lists, including the MERFISH panel with log2 elderly / adult ratios)
    with zipfile.ZipFile(RAW / "jeffries_MOESM3.zip") as z:
        name = [n for n in z.namelist() if n.endswith("S11_Gene_Lists.xlsx")][0]
        xl = pd.ExcelFile(io.BytesIO(z.read(name)))
        rows = []
        for sh in xl.sheet_names:
            df = xl.parse(sh, header=None)
            for i in range(len(df)):
                vals = [str(v).strip() for v in df.iloc[i].tolist()]
                if any(v in STAT_GENES for v in vals):
                    rows.append([sh, i] + vals)
            hdr = df.head(3).astype(str).values.tolist()
            pd.DataFrame(hdr).to_csv(OUT / f"jeffries_S11_header_{sh.replace(' ', '_')}.tsv", sep="\t", index=False, header=False)
        pd.DataFrame(rows).to_csv(OUT / "jeffries_S11_rows.tsv", sep="\t", index=False, header=False)
        print("jeffries S11 sheets", xl.sheet_names, "rows", len(rows), flush=True)


def frohlich():
    """Tables S6 (subtypes), S9 (major cell types), S10 (all nuclei pooled): age association per year."""
    import openpyxl
    wb = openpyxl.load_workbook(RAW / "41593_2024_1742_MOESM2_ESM.xlsx", read_only=True)
    rows = []
    for sh in ["Table S6", "Table S9", "Table S10"]:
        hdr = None
        for i, row in enumerate(wb[sh].iter_rows(values_only=True)):
            if i == 2:
                hdr = [str(c) for c in row[:10]]
                if hdr[:2] != ["assay", "ID"]:
                    raise ValueError(f"unexpected header in {sh}: {hdr}")
                continue
            if i > 2 and row[1] in STAT_GENES:
                rows.append([sh] + list(row[:10]))
    wb.close()
    df = pd.DataFrame(rows, columns=["table"] + hdr)
    df.sort_values(["table", "ID", "assay"]).to_csv(OUT / "frohlich_rows.tsv", sep="\t", index=False)
    print("frohlich rows", len(df), flush=True)


def psychad():
    import pyreadr
    tmp = OUT / "psychad_tmp"
    tmp.mkdir(exist_ok=True)
    with zipfile.ZipFile(RAW / "41586_2026_10271_MOESM3_ESM.zip") as z:
        for k in ("4", "7"):
            name = [n for n in z.namelist() if n.endswith(f"Supplementary_Data_{k}.rds")][0]
            p = tmp / f"Supplementary_Data_{k}.rds"
            p.write_bytes(z.read(name))
            df = next(iter(pyreadr.read_r(str(p)).values()))
            sub = df[df["ID"].isin(STAT_GENES)].copy()
            sort = ["ID", "group", "assay"] if "group" in sub.columns else ["ID", "assay"]
            sub.sort_values(sort).to_csv(OUT / f"psychad_data{k}.tsv", sep="\t", index=False)
            if k == "4":
                # which subclasses were tested in each age group (any gene), to count subclasses per class
                tested = df.groupby(["group", "assay"]).size().rename("n_genes").reset_index()
                tested.sort_values(["group", "assay"]).to_csv(OUT / "psychad_data4_tested.tsv", sep="\t", index=False)
            print("psychad data", k, df.shape, "rows kept", len(sub), flush=True)
            p.unlink()
    tmp.rmdir()


if __name__ == "__main__":
    steps = sys.argv[1:] or ["braincloud", "gtex", "geo", "gse71620", "ukbec", "brainspan", "jeffries", "frohlich", "psychad"]
    for s in steps:
        if s == "geo":
            geo570("gse11882")
            geo570("gse53890")
        else:
            globals()[s]()
