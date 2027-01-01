"""Loaders for the 22 left-ventricle cohorts (failing vs non-failing) from the GEO files fetched by fetch_data.sh.

Each loader returns a dict with
  name, kind ('array' | 'rnaseq' | 'ratio'), unit (string),
  probe: probe x sample matrix on log scale (microarrays only, else None),
  gene:  gene x sample matrix on log scale (highest-mean probe per symbol for arrays; summed or averaged for RNA-seq),
  meta:  DataFrame indexed by sample with 'grp' in {'HF', 'NF'} and 'isch' (1 ischemic, 0 not, NaN unknown).
Samples that are neither end-stage failing left ventricle (HF) nor non-failing control (NF) are dropped: post-LVAD
samples, right ventricles, pooled or fetal controls, and the other disease arms of GSE133054.

FAMILY gives the platform family used for the within-sample rank scale: F1 Affymetrix 3' arrays (GPL96/GPL570),
F2 Affymetrix Gene ST arrays (GPL6244/GPL11532), F3c count-based RNA-seq, F3len length-normalized RNA-seq (FPKM/RPKM),
none for platforms with a single cohort or ratio values.
"""
import gzip
import io
import re
import tarfile

import numpy as np
import pandas as pd

from common import GEO

G = str(GEO) + "/"


# ---------------------------------------------------------------- parsing helpers
def read_series(path, want_table=True):
    meta, rows, header, intable = {}, [], None, False
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                intable = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if intable:
                if not want_table:
                    break
                p = line.rstrip("\n").split("\t")
                if header is None:
                    header = [x.strip('"') for x in p]
                    continue
                rows.append(p)
            elif line.startswith("!Sample_"):
                p = line.rstrip("\n").split("\t")
                k = p[0]
                vals = [x.strip('"') for x in p[1:]]
                if k in meta:            # repeated keys become key.2, key.3, ...
                    i = 2
                    while f"{k}.{i}" in meta:
                        i += 1
                    k = f"{k}.{i}"
                meta[k] = vals
    md = pd.DataFrame(meta)
    expr = None
    if want_table and header is not None and rows:
        expr = pd.DataFrame([r[1:] for r in rows], index=[r[0].strip('"') for r in rows], columns=header[1:])
        expr = expr.apply(pd.to_numeric, errors="coerce")
    return md, expr


def chars(md):
    """'key: value' characteristics columns -> one column per key (lower case)."""
    out = pd.DataFrame(index=md.index)
    for c in md.columns:
        if c.startswith("!Sample_characteristics_ch1"):
            for i, v in md[c].items():
                k, sep, val = v.partition(": ")
                if sep:
                    out.loc[i, k.strip().lower()] = val
    return out


_gpl = {}


def gpl_map(gpl):
    """Probe ID -> single gene symbol (probes annotated to several symbols are dropped)."""
    if gpl in _gpl:
        return _gpl[gpl]
    if gpl in ("GPL10558", "GPL887"):
        fh = open(f"{G}gpl/{gpl}.txt", errors="replace")
        idc, symc, start = "ID", {"GPL10558": "Symbol", "GPL887": "GENE_SYMBOL"}[gpl], None
    else:
        fh = gzip.open(f"{G}gpl/{gpl}.annot.gz", "rt", errors="replace")
        idc, symc, start = "ID", "Gene symbol", "!platform_table_begin"
    m = {}
    with fh as f:
        intab = start is None
        hdr = None
        for line in f:
            if not intab:
                if line.startswith(start):
                    intab = True
                continue
            if line.startswith("!platform_table_end"):
                break
            p = line.rstrip("\n").split("\t")
            if hdr is None:
                if p[0] != idc:
                    continue
                hdr = p
                iid, isym = hdr.index(idc), hdr.index(symc)
                continue
            if len(p) <= isym:
                continue
            s = p[isym].strip()
            if s and "///" not in s and s not in ("---", "nan"):
                m[p[iid].strip('"')] = s
    if not m:
        raise RuntimeError(f"{gpl}: empty probe annotation")
    _gpl[gpl] = m
    return m


def to_log(x):
    """log2(x + 1) if the values look linear (99th percentile above 50), else unchanged."""
    if np.nanpercentile(x.to_numpy(float), 99) > 50:
        return np.log2(x.clip(lower=0) + 1.0)
    return x


def collapse_max(probe, idmap):
    e = probe.loc[[i for i in probe.index if i in idmap]]
    sym = pd.Series([idmap[i] for i in e.index], index=e.index)
    best = e.mean(axis=1).groupby(sym).idxmax()
    g = e.loc[best.values]
    g.index = best.index
    return g


def array_cohort(name, fn, gpl, labeler):
    md, ex = read_series(G + fn)
    md.index = md["!Sample_geo_accession"]
    ch = chars(md)
    ch.index = md.index
    meta = pd.concat([md, ch], axis=1)
    meta = meta.loc[:, ~meta.columns.duplicated()]
    grp, isch = labeler(meta)
    meta["grp"], meta["isch"] = grp, isch
    meta = meta[meta["grp"].isin(["HF", "NF"])]
    ex = to_log(ex[[c for c in meta.index if c in ex.columns]])
    return dict(name=name, kind="array", gpl=gpl, unit="microarray", probe=ex, gene=collapse_max(ex, gpl_map(gpl)),
                meta=meta.loc[ex.columns, ["grp", "isch"]])


def rnaseq(name, gene, grp, isch, unit):
    meta = pd.DataFrame({"grp": grp, "isch": isch}, index=gene.columns)
    keep = meta["grp"].isin(["HF", "NF"]).values
    return dict(name=name, kind="rnaseq", gpl=None, unit=unit, probe=None, gene=gene.loc[:, keep], meta=meta[keep])


_ens = None


def ens_map():
    """Ensembl gene ID -> symbol, from the GSE116250 RPKM table (columns Gene, Common_name)."""
    global _ens
    if _ens is None:
        t = pd.read_csv(G + "GSE116250_rpkm.txt.gz", sep="\t", usecols=[0, 1])
        _ens = dict(zip(t.iloc[:, 0].astype(str), t.iloc[:, 1].astype(str)))
    return _ens


def ens_to_sym(t, how):
    em = ens_map()
    t = t.loc[[i in em for i in t.index]]
    t.index = [em[i] for i in t.index]
    return t.groupby(level=0).sum() if how == "sum" else t.groupby(level=0).mean()


def pat(col, nf, hf, isch_pat=None):
    """Labeler from regular expressions on one metadata column."""
    def f(m):
        v = m[col].astype(str)
        g = np.where(v.str.contains(nf, case=False, regex=True), "NF",
                     np.where(v.str.contains(hf, case=False, regex=True), "HF", "x"))
        isch = (v.str.contains(isch_pat, case=False, regex=True).astype(float).values if isch_pat else np.zeros(len(v)))
        return g, isch
    return f


# ---------------------------------------------------------------- Penn biobank datasets
def L_GSE141910():
    md, _ = read_series(G + "GSE141910_series_matrix.txt.gz", want_table=False)
    ch = chars(md)
    ch.index = md["!Sample_title"].values
    cols = {}
    with tarfile.open(G + "GSE141910_RAW.tar") as tf:
        for m in sorted(tf.getmembers(), key=lambda m: m.name):
            s = pd.read_csv(io.BytesIO(gzip.decompress(tf.extractfile(m).read())), index_col=0)
            cols[s.columns[0]] = s.iloc[:, 0]
    g = ens_to_sym(pd.DataFrame(cols), "mean")[ch.index]
    grp = np.where(ch["etiology"].str.contains("Non-Failing"), "NF", "HF")
    return rnaseq("GSE141910", g, grp, np.zeros(len(grp)), "log2 CPM (count-based)")


def L_GSE57338():
    return array_cohort("GSE57338", "GSE57338_series_matrix.txt.gz", "GPL11532",
                        pat("disease status", r"^non-failing", r"idiopathic|ischemic", r"ischemic"))


def L_GSE5406():
    def lab(m):
        v = m["!Sample_characteristics_ch1"].astype(str)
        g = np.where(v.str.contains("unused donor", case=False), "NF", "HF")
        isch = v.str.contains("ischemic", case=False) & ~v.str.contains("non-?ischemic|idiopathic", case=False)
        return g, isch.astype(float).values
    return array_cohort("GSE5406", "GSE5406_series_matrix.txt.gz", "GPL96", lab)


# ---------------------------------------------------------------- other cohorts
def L_GSE116250():
    t = pd.read_csv(G + "GSE116250_rpkm.txt.gz", sep="\t")
    t = t.drop(columns=["Gene"]).groupby("Common_name").sum()
    g = np.log2(t.clip(lower=0) + 1)
    c = pd.Series(g.columns)
    return rnaseq("GSE116250", g, np.where(c.str.startswith("NF"), "NF", "HF"), c.str.startswith("ICM").astype(float).values,
                  "RPKM (length-normalized)")


def L_GSE21610():
    def lab(m):
        t = m["!Sample_title"].astype(str)
        g = np.where(t.str.match(r"^NF"), "NF", np.where(t.str.contains("VAD-IP"), "HF", "x"))
        return g, m["disease status"].astype(str).str.contains("ischemic").astype(float).values
    return array_cohort("GSE21610", "GSE21610_series_matrix.txt.gz", "GPL570", lab)


def L_GSE165303():
    t = pd.read_csv(G + "GSE165303_RNA-Seq_master_table.txt.gz", sep="\t", low_memory=False)
    t.index = t["ENSEMBLE"].astype(str).str.split(".").str[0]
    sc = [c for c in t.columns if c.startswith("NF-") or c.startswith("DCM-")]
    g = to_log(ens_to_sym(t[sc].apply(pd.to_numeric, errors="coerce"), "mean"))
    return rnaseq("GSE165303", g, np.where(pd.Series(sc).str.startswith("NF"), "NF", "HF"), np.zeros(len(sc)),
                  "DESeq2 VST (count-based)")


def L_GSE135055():
    md, _ = read_series(G + "GSE135055_series_matrix.txt.gz", want_table=False)
    md = md[md["!Sample_library_strategy"] == "RNA-Seq"]
    lab = dict(zip(md["!Sample_description.2"].values, md["!Sample_source_name_ch1"].values))
    t = pd.read_csv(G + "GSE135055_FPKM_Expression_Matrix.txt.gz", sep="\t", low_memory=False)
    sc = [c for c in t.columns if c.startswith("Sample ")]
    g = np.log2(t[["gene_name"] + sc].groupby("gene_name").sum().clip(lower=0) + 1)
    grp = np.array(["NF" if lab[c] == "Healthy donor" else "HF" for c in sc])
    return rnaseq("GSE135055", g, grp, np.zeros(len(sc)), "FPKM (length-normalized)")


def L_GSE46224():
    t = pd.read_csv(G + "GSE46224_Yang_et_al_human_heart_RNASeq.txt.gz", sep="\t", index_col=0).groupby(level=0).sum()
    keep = [c for c in t.columns if "LVAD" not in c]          # drop post-LVAD samples
    c = pd.Series(keep)
    return rnaseq("GSE46224", np.log2(t[keep].clip(lower=0) + 1), np.where(c.str.startswith("NF"), "NF", "HF"),
                  c.str.startswith("ICM").astype(float).values, "normalized reads (length-normalized)")


def L_GSE79962():
    return array_cohort("GSE79962", "GSE79962_series_matrix.txt.gz", "GPL6244",
                        pat("condition", r"nonfailing", r"ischemic heart|dilated", r"ischemic heart"))


def L_GSE29819():
    def lab(m):
        v = m["indication"].astype(str)
        g = np.where(v.str.contains("Non-Failing"), "NF", np.where(v.str.contains("Dilated|Arrhythmogenic"), "HF", "x"))
        return np.where(m["ventricle"].astype(str) == "left", g, "x"), np.zeros(len(v))
    return array_cohort("GSE29819", "GSE29819_series_matrix.txt.gz", "GPL570", lab)


def L_GSE42955():
    return array_cohort("GSE42955", "GSE42955_series_matrix.txt.gz", "GPL6244",
                        pat("!Sample_source_name_ch1", r"Normal", r"cardiomyopathy", r"Ischemic"))


def L_GSE3585():
    return array_cohort("GSE3585", "GSE3585_series_matrix.txt.gz", "GPL96",
                        pat("!Sample_characteristics_ch1", r"Non failing", r"Dilated"))


def L_GSE1869():
    def lab(m):
        t, d = m["!Sample_title"].astype(str), m["!Sample_description"].astype(str)
        return (np.where(t.str.match(r"^N\d+$"), "NF", "HF"),
                (d.str.contains(r", ischemic") & ~d.str.contains("nonischemic")).astype(float).values)
    return array_cohort("GSE1869", "GSE1869_series_matrix.txt.gz", "GPL96", lab)


def L_GSE76701():
    def lab(m):
        t = m["!Sample_title"].astype(str)
        return np.where(t.str.startswith("Non-failing"), "NF", "HF"), np.ones(len(t))
    return array_cohort("GSE76701", "GSE76701_series_matrix.txt.gz", "GPL570", lab)


def L_GSE52601():
    def lab(m):
        s = m["!Sample_source_name_ch1"].astype(str)
        g = np.where(s == "failing myocardium_before LVAD support", "HF",
                     np.where(s == "non-failing postnatal myocardium", "NF", "x"))
        return g, m["disease"].astype(str).str.contains("Ischemic").astype(float).values
    return array_cohort("GSE52601", "GSE52601_series_matrix.txt.gz", "GPL10558", lab)


def L_GSE9800():
    md, ex = read_series(G + "GSE9800_series_matrix.txt.gz")
    md.index = md["!Sample_geo_accession"]
    v = md["!Sample_characteristics_ch1"].astype(str)
    title = md["!Sample_title"].astype(str)
    hf = v.str.contains("Dilated cardiomyopath|Ischemic cardiomyopathy", case=False)
    # controls: the individual (not pooled) commercial normal myocardium samples, titled "Normal myocardium sold
    # commercially (A, C, D, F, G, H)" (the characteristics field drops "Normal" for C, D, F, and H), and the two
    # non-disease hearts; sample H is left out because 41% of its values are missing
    miss = ex.isna().mean(axis=0).reindex(md.index).fillna(1.0)
    nf = (title.str.match(r"Normal myocardium sold commercially|Non-disease heart", case=False)
          & ~title.str.contains("Pooled", case=False) & (miss < 0.1).values)
    nbad = int((title.str.match("Normal myocardium sold commercially") & (miss >= 0.1).values).sum())
    if nbad:
        print(f"GSE9800: {nbad} commercial control sample(s) left out for missing values", flush=True)
    meta = pd.DataFrame({"grp": np.where(hf, "HF", np.where(nf, "NF", "x")),
                         "isch": v.str.contains("Ischemic", case=False).astype(float).values}, index=md.index)
    meta = meta[meta.grp.isin(["HF", "NF"])]
    ex = ex[meta.index]
    return dict(name="GSE9800", kind="ratio", gpl="GPL887", unit="two-color log ratio", probe=ex,
                gene=collapse_max(ex, gpl_map("GPL887")), meta=meta)


def L_GSE55296():
    cnt = pd.read_csv(G + "GSE55296_count_data.txt.gz", sep="\t", header=0, index_col=None, low_memory=False)
    cnt = cnt.dropna(axis=1, how="all")
    cols = list(cnt.columns)
    cnt = cnt.rename(columns={cols[0]: "ens", cols[1]: "sym"})
    rd = pd.read_csv(G + "GSE55296_processed_data_readme.txt", sep="\t")
    rd.columns = ["gsm", "title", "col"]
    lab = dict(zip(rd["col"].astype(str).str.strip(), rd["title"].astype(str)))
    sc = [c for c in cnt.columns if c in lab]
    num = cnt[sc].apply(lambda c: pd.to_numeric(c, errors="coerce"))
    nbad = int(num.isna().sum().sum())
    if nbad:
        print(f"WARNING GSE55296: {nbad} non-numeric count cells set to 0", flush=True)
    num = num.fillna(0)
    num.index = cnt["sym"].astype(str).values
    mat = num[cnt["sym"].notna().values].groupby(level=0).sum()
    g = np.log2(mat.div(mat.sum(axis=0), axis=1) * 1e6 + 1)
    t = pd.Series([lab[c] for c in sc])
    grp = np.where(t.str.contains("Control"), "NF", np.where(t.str.contains("Ischemic|Dilated"), "HF", "x"))
    return rnaseq("GSE55296", g, grp, t.str.contains("Ischemic").astype(float).values, "counts -> log2 CPM (count-based)")


def L_GSE48166():
    f = pd.read_csv(G + "GSE48166_Cufflinks_FPKM.txt.gz", sep="\t", low_memory=False)
    sc = [c for c in f.columns if re.match(r"^(ctrl|ICM)_\d+$", c)]
    mat = f[["geneSymbol"] + sc].dropna(subset=["geneSymbol"]).groupby("geneSymbol").sum()
    c = pd.Series(sc)
    return rnaseq("GSE48166", np.log2(mat.clip(lower=0) + 1), np.where(c.str.startswith("ctrl"), "NF", "HF"),
                  c.str.startswith("ICM").astype(float).values, "FPKM (length-normalized)")


def L_GSE133054():
    f = pd.read_csv(G + "GSE133054_human_heart_tissue_readCount.csv.gz", index_col=0)
    f.index = f.index.astype(str)
    # Entrez gene ID -> symbol through the GPL570 annotation (IDs with a single symbol only)
    with gzip.open(G + "gpl/GPL570.annot.gz", "rt", errors="replace") as fh:
        lines = fh.read().split("\n")
    a = [i for i, l in enumerate(lines) if l.startswith("!platform_table_begin")][0] + 1
    b = [i for i, l in enumerate(lines) if l.startswith("!platform_table_end")][0]
    t = pd.read_csv(io.StringIO("\n".join(lines[a:b])), sep="\t", dtype=str, low_memory=False)
    e2s = {}
    for e, s in zip(t["Gene ID"].fillna("").astype(str), t["Gene symbol"].fillna("").astype(str)):
        if "///" in e or "///" in s or e in ("nan", "") or s in ("nan", ""):
            continue
        e2s.setdefault(e, set()).add(s)
    e2s = {k: next(iter(v)) for k, v in e2s.items() if len(v) == 1}
    cpm = np.log2(f.div(f.sum(axis=0), axis=1) * 1e6 + 1)
    g = cpm.loc[[i for i in cpm.index if i in e2s]]
    g.index = [e2s[i] for i in g.index]
    g = g.groupby(level=0).mean()
    c = pd.Series(g.columns)
    grp = np.where(c.str.startswith("HF"), "HF", np.where(c.str.startswith("NCM"), "NF", "x"))
    return rnaseq("GSE133054", g, grp, np.full(len(c), np.nan), "counts -> log2 CPM (count-based)")


def L_GSE328059():
    md, _ = read_series(G + "GSE328059_series_matrix.txt.gz", want_table=False)
    lib2title = {}
    dcols = [c for c in md.columns if c.startswith("!Sample_description")]
    for i, t_ in enumerate(md["!Sample_title"]):
        for c in dcols:
            mm = re.search(r"Library name:\s*(\S+)", str(md[c].iloc[i]))
            if mm:
                lib2title[mm.group(1)] = t_
    f = pd.read_csv(G + "GSE328059_Derivation_Cohort_Repository_Analysis_R-Log_Values.csv.gz", low_memory=False)
    symc = f.columns[1]
    sc = [c for c in f.columns[2:] if c in lib2title]
    mat = f[[symc] + sc].dropna(subset=[symc]).groupby(symc).mean().apply(pd.to_numeric, errors="coerce").dropna()
    ttl = pd.Series([lib2title[c] for c in sc])
    # failing hearts sampled at LVAD implantation (PRE-R, PRE-NR) vs donors; post-LVAD samples (POST-*) are dropped,
    # as in the other LVAD cohorts, because they are unloaded hearts and largely the same patients again
    grp = np.where(ttl.str.contains("DONOR"), "NF", np.where(ttl.str.contains(r", PRE-"), "HF", "x"))
    return rnaseq("GSE328059", mat, grp, np.full(len(sc), np.nan), "rlog (count-based)")


def L_GSE71613():
    t = pd.read_csv(G + "GSE71613_counts.txt.gz", sep="\t", index_col=0)
    t.index = t.index.astype(str).str.split(".").str[0]
    t = ens_to_sym(t, "sum")
    g = np.log2(t.clip(lower=0) + 1) if np.nanmax(t.values) > 100 else t
    c = pd.Series(g.columns)
    return rnaseq("GSE71613", g, np.where(c.str.startswith("Ctrl"), "NF", "HF"), np.zeros(len(c)),
                  "normalized counts (count-based)")


def L_GSE1145():
    def lab(m):
        t = m["!Sample_title"].astype(str)
        return np.where(t.str.contains("PA-N"), "NF", "HF"), t.str.contains(r"PA-S|Hs_S").astype(float).values
    return array_cohort("GSE1145", "GSE1145-GPL570_series_matrix.txt.gz", "GPL570", lab)


# name: (loader, role, platform family)
LOADERS = {
    "GSE141910": (L_GSE141910, "Penn", "F3c"),
    "GSE57338": (L_GSE57338, "Penn", "F2"),
    "GSE5406": (L_GSE5406, "Penn", "F1"),
    "GSE116250": (L_GSE116250, "other", "F3len"),
    "GSE21610": (L_GSE21610, "other", "F1"),
    "GSE165303": (L_GSE165303, "other", "F3c"),
    "GSE135055": (L_GSE135055, "other", "F3len"),
    "GSE46224": (L_GSE46224, "other", "F3len"),
    "GSE79962": (L_GSE79962, "other", "F2"),
    "GSE29819": (L_GSE29819, "other", "F1"),
    "GSE42955": (L_GSE42955, "other", "F2"),
    "GSE3585": (L_GSE3585, "other", "F1"),
    "GSE1869": (L_GSE1869, "other", "F1"),
    "GSE76701": (L_GSE76701, "other", "F1"),
    "GSE52601": (L_GSE52601, "other", "none"),
    "GSE9800": (L_GSE9800, "other", "none"),
    "GSE55296": (L_GSE55296, "other", "F3c"),
    "GSE48166": (L_GSE48166, "other", "F3len"),
    "GSE133054": (L_GSE133054, "other", "F3c"),
    "GSE328059": (L_GSE328059, "other", "F3c"),
    "GSE71613": (L_GSE71613, "other", "F3c"),
    "GSE1145": (L_GSE1145, "other", "F1"),
}
