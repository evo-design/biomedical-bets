"""RNA and ribosome-footprint contrasts in public human fibroblast senescence series.

    python3 analysis/<slug>/01_rna_contrasts.py

Reads the GEO count tables downloaded by fetch_data.sh into DATA/<slug>/dl and, for each contrast, takes the
difference of group means of log2(CPM + 0.2) (senescent or treated minus control) for a few genes and for the log2
ratios PAFAH1B3/PAFAH1B2 (B3_B2) and VAT1L/VAT1 (VL_V). CPM uses all gene rows of each library (HTSeq or STAR summary
rows such as __alignment_not_unique or N_multimapping are dropped). Microarray (GSE19018) values are the series-matrix
log values, which the submitters centered on each probe's median across the 12 arrays; because centering removes
probe brightness, a gene's value is the mean of all GPL570 probes annotated to that gene alone (a rule that does not
look at the data), and each probe's own contrasts are written to results/gse19018_probes.tsv.

Contrast classes:
  fib_sen     19 senescent-versus-control fibroblast contrasts (GSE130727 7, GSE63577 5, GSE268487 2, GSE227766 2,
              and three held-out series: GSE56293, GSE61130, GSE19018)
  endo_sen    2 irradiated endothelial contrasts (GSE130727)
  quiescence  quiescent versus proliferating fibroblasts (GSE268487, GSE227766)
  footprint   ribosome-footprint contrasts (GSE227766)
  other       old non-senescent IMR90 (GSE19018, 3% oxygen)

Writes results/rna_contrasts.tsv and results/footprint_counts.tsv (raw read counts per ribosome-profiling library).
The script was shared by three fibroblast senescence bets (the folder name sets the data path); this copy differs from
the others only in the GSE19018 probe rule (mean of probes rather than the highest mean centered value).
"""
import gzip
import io
import re
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / HERE.name / "dl"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
sys.path.insert(0, str(DL / "pylib" / "xlrd-2.0.1-py2.py3-none-any.whl"))
import xlrd  # noqa: E402

ENS = {"PAFAH1B3": "ENSG00000079462", "PAFAH1B2": "ENSG00000168092", "PAFAH1B1": "ENSG00000007168",
       "VAT1L": "ENSG00000171724", "VAT1": "ENSG00000108828", "IGIP": "ENSG00000182700",
       "MKI67": "ENSG00000148773", "CDKN1A": "ENSG00000124762"}
GENES = list(ENS)
OFF = 0.2
rows = []


def lcpm(counts):
    """counts: genes x samples (gene rows only). Returns log2(CPM + 0.2) for GENES."""
    counts = counts.astype(float)
    lib = counts.sum(axis=0)
    return np.log2(counts.loc[[ENS[g] for g in GENES]].div(lib, axis=1) * 1e6 + OFF).set_axis(GENES, axis=0)


def add(dataset, contrast, cls, L, ctrl, case, note=""):
    """L: GENES x samples of log values; ctrl, case: column lists."""
    if len(ctrl) < 2 or len(case) < 2:
        raise SystemExit(f"{dataset} {contrast}: too few samples ({ctrl}, {case})")
    d = L[case].mean(axis=1) - L[ctrl].mean(axis=1)
    rows.append(dict(dataset=dataset, contrast=contrast, cls=cls, n_ctrl=len(ctrl), n_case=len(case),
                     B3_B2=d["PAFAH1B3"] - d["PAFAH1B2"], VL_V=d["VAT1L"] - d["VAT1"],
                     **{g: d[g] for g in GENES}, note=note))


def series_titles(path):
    acc = tt = None
    for line in gzip.open(path, "rt"):
        if line.startswith("!Sample_title"):
            tt = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
        if line.startswith("!Sample_geo_accession"):
            acc = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
    return dict(zip(acc, tt))


# ---------------------------------------------------------------- GSE130727 (Casella et al. 2019): 8 senescence models
d = DL / "GSE130727"
cnt = {}
with tarfile.open(d / "GSE130727_RAW.tar") as tf:
    for m in tf.getmembers():
        t = pd.read_csv(gzip.GzipFile(fileobj=tf.extractfile(m)), sep="\t", index_col=0)
        cnt[m.name.split("_")[0]] = t.iloc[:, 0]
C = pd.DataFrame(cnt)
C.index = C.index.astype(str).str.split(".").str[0]
C = C[C.index.str.startswith("ENSG")]
T = {}
for f in ("GSE130727-GPL16791_series_matrix.txt.gz", "GSE130727-GPL20301_series_matrix.txt.gz"):
    T.update(series_titles(d / f))
T = pd.Series(T)
L = lcpm(C)


def pick(pattern):
    s = sorted(T[T.str.fullmatch(pattern)].index)
    if len(s) < 2:
        raise SystemExit(f"GSE130727: pattern {pattern} matched {s}")
    return s


for name, cls, a, b in [
        ("HAEC irradiated", "endo_sen", r"HAEC IR- \d", r"HAEC IR\+ \d"),
        ("HUVEC irradiated", "endo_sen", r"HUVEC IR- \d", r"HUVEC IR\+ \d"),
        ("IMR-90 irradiated", "fib_sen", r"IMR-90 PDL15 \d", r"IMR-90 IR\+ \d"),
        ("IMR-90 replicative", "fib_sen", r"IMR-90 PDL15 \d", r"IMR-90 PDL52 \d"),
        ("WI-38 doxorubicin", "fib_sen", r"WI-38 Dox- \d", r"WI-38 Dox\+ \d"),
        ("WI-38 oncogenic RAS", "fib_sen", r"WI-38 EV \d", r"WI-38 HRAS\(G12v\) \d"),
        ("WI-38 doxorubicin, repeat", "fib_sen", r"WI-38 Dox- \d Repeat", r"WI-38 Dox\+ \d Repeat"),
        ("WI-38 irradiated", "fib_sen", r"WI-38 IR- \d", r"WI-38 IR\+ \d"),
        ("WI-38 replicative", "fib_sen", r"WI-38 Proliferating Control \d", r"WI-38 Replicative Exhaustion \d")]:
    add("GSE130727", name, cls, L, pick(a), pick(b))

# ---------------------------------------------------------------- GSE63577 (Marthandan et al. 2016): 5 strains
wb = xlrd.open_workbook(file_contents=gzip.open(DL / "GSE63577" / "GSE63577_counts_rpkm_exvivo_jenage_data.xls.gz").read())
sh = wb.sheet_by_name("counts")
hdr = sh.row_values(0)
K = pd.DataFrame([sh.row_values(i) for i in range(1, sh.nrows)], columns=hdr)
K = K.set_index(K["ensembl_gene_id"].astype(str)).iloc[:, 4:].astype(float)
K = K[K.index.str.startswith("ENSG")]
L = lcpm(K)
for strain, y, o in [("BJ", "BJ_Y", "BJ_OLD_"), ("IMR-90", "IMR90_Y", "IMR90_O"), ("WI-38", "WI_38_Y", "WI_38_O"),
                     ("HFF", "HFF_PD16_", "HFF_PD74_"), ("MRC-5", "MRC_5_PD32_", "MRC_5_PD72_")]:
    add("GSE63577", f"{strain} replicative", "fib_sen", L, [c for c in K.columns if c.startswith(y)],
        [c for c in K.columns if c.startswith(o)])

# ---------------------------------------------------------------- GSE268487 (LF1 lung fibroblasts): P, Q, S
lf = pd.read_csv(DL / "GSE268487" / "GSE268487_pro_qui_sen_ft_counts.txt.gz", sep="\t", index_col=0)
lf.columns = lf.columns.str.strip()
lf.index = lf.index.astype(str)
lf = lf[lf.index.str.startswith("ENSG")]
lf.index = lf.index.str.split(".").str[0]
L = lcpm(lf)
P_, Q_, S_ = ["pro1", "pro2", "pro3"], ["qui1", "qui2", "qui3"], ["sen1", "sen2", "sen3"]
add("GSE268487", "LF1 replicative vs proliferating", "fib_sen", L, P_, S_)
add("GSE268487", "LF1 replicative vs quiescent", "fib_sen", L, Q_, S_)
add("GSE268487", "LF1 quiescent vs proliferating", "quiescence", L, P_, Q_)

# ---------------------------------------------------------------- GSE227766 (IMR-90 RNA-seq and ribosome profiling)
cols = {}
with tarfile.open(DL / "GSE227766" / "GSE227766_RAW.tar") as tf:
    for m in tf.getmembers():
        n = m.name
        if not n.startswith("GSM7107"):   # the 2024 add-on libraries (GSM85083xx) belong to another experiment
            continue
        t = pd.read_csv(io.BytesIO(gzip.decompress(tf.extractfile(m).read())), sep="\t", header=None, index_col=0)
        t = t[~t.index.astype(str).str.startswith("N_")]
        if "Ribo" in n:
            kind = "Ribo"
            grp = {"Cyc": "C", "Qui": "Q", "IR": "IR", "Etop": "E"}[re.search(r"_T_(Cyc|Qui|IR|Etop)_", n).group(1)]
        else:
            kind = "RNA"
            grp = re.search(r"_(C|Q|IR|E)(\d)_RNA", n).group(1)
        # STAR columns: 1 unstranded, 2 forward, 3 reverse. The libraries are strand-specific (RNA-seq reads on the
        # reverse strand, ribosome footprints on the forward strand), so the dominant stranded column is used.
        tot2, tot3 = t[2].sum(), t[3].sum()
        if max(tot2, tot3) < 5 * min(tot2, tot3):
            raise SystemExit(f"GSE227766 {n}: library does not look strand-specific ({tot2} vs {tot3})")
        cols[(kind, grp, n.split("_")[0])] = t[2] if tot2 > tot3 else t[3]
if len(cols) != 23:
    raise SystemExit(f"GSE227766: expected 23 libraries, found {len(cols)}")
fp_rows = []
for kind in ("RNA", "Ribo"):
    keys = sorted(k for k in cols if k[0] == kind)
    M = pd.concat({k[2]: cols[k] for k in keys}, axis=1)
    M.index = M.index.astype(str).str.split(".").str[0]
    L = lcpm(M)
    g = {k[2]: k[1] for k in keys}
    by = {x: sorted(s for s in g if g[s] == x) for x in ("C", "Q", "IR", "E")}
    cls_s, cls_q = ("fib_sen", "quiescence") if kind == "RNA" else ("footprint", "footprint")
    add("GSE227766", f"IMR-90 {kind} irradiated vs quiescent", cls_s, L, by["Q"], by["IR"])
    add("GSE227766", f"IMR-90 {kind} etoposide vs quiescent", cls_s, L, by["Q"], by["E"])
    add("GSE227766", f"IMR-90 {kind} quiescent vs cycling", cls_q, L, by["C"], by["Q"])
    for s in sorted(g):
        fp_rows.append(dict(assay=kind, library=s, group=g[s], total_gene_reads=int(M[s].sum()),
                            **{gn: int(M.loc[ENS[gn], s]) for gn in ("IGIP", "VAT1L", "PAFAH1B3", "PAFAH1B2")}))

# ---------------------------------------------------------------- held-out series
# GSE56293: BJ replicative senescence (young vs late passage, untreated arms only)
d = {}
with tarfile.open(DL / "GSE56293" / "GSE56293_RAW.tar") as tf:
    for m in tf.getmembers():
        if "gene_counts" not in m.name:
            continue
        t = pd.read_csv(gzip.GzipFile(fileobj=tf.extractfile(m)), sep="\t", header=None, index_col=0)
        d[m.name.split("_")[0]] = t.iloc[:, -1]
X = pd.DataFrame(d)
X = X.loc[~X.index.astype(str).str.startswith("__")]
X.index = X.index.astype(str)
tt = series_titles(DL / "GSE56293" / "GSE56293_series_matrix.txt.gz")
lib = X.astype(float).sum()
Lsym = np.log2(X.reindex(GENES).astype(float).div(lib, axis=1) * 1e6 + OFF)
if Lsym.isna().any().any():
    raise SystemExit("GSE56293: gene symbol missing")
add("GSE56293", "BJ replicative", "fib_sen", Lsym, sorted(a for a, b in tt.items() if b.startswith("young")),
    sorted(a for a, b in tt.items() if b.startswith("late_9")))

# GSE61130: IMR-90 ER:RAS oncogene-induced senescence (empty vector +4OHT vs -4OHT), FPKM by gene symbol
f = pd.read_excel(DL / "GSE61130" / "GSE61130_FPKM_BRF1_RNASeq.xlsx")
f = f.groupby("Gene").sum(numeric_only=True)
minus = [c for c in f.columns if re.fullmatch(r"EV - 4OHT Rep\d", c)]
plus = [c for c in f.columns if re.fullmatch(r"EV \+ 4OHT Rep\d", c)]
add("GSE61130", "IMR-90 oncogenic RAS", "fib_sen", np.log2(f.reindex(GENES)[minus + plus] + OFF), minus, plus)

# GSE19018: IMR-90 replicative senescence at 20% oxygen (Affymetrix GPL570)
ann = pd.read_csv(DL / "GPL570" / "GPL570.annot.gz", sep="\t", skiprows=27, low_memory=False)
probe = ann[ann["Gene symbol"].isin(GENES)][["ID", "Gene symbol"]]
lines = gzip.open(DL / "GSE19018" / "GSE19018_series_matrix.txt.gz", "rt").read().splitlines()
ti = [x.strip('"') for x in next(l for l in lines if l.startswith("!Sample_title")).split("\t")[1:]]
st = next(i for i, l in enumerate(lines) if l.startswith("!series_matrix_table_begin"))
mat = pd.read_csv(io.StringIO("\n".join(lines[st + 1:-1])), sep="\t", index_col=0)
mat.columns = ti
pm = mat.loc[mat.index.isin(probe.ID)].copy()
pm["sym"] = probe.set_index("ID").reindex(pm.index)["Gene symbol"]
# Series-matrix values are centered on each probe's median across the 12 arrays (every probe's median is 0), so the
# mean of a probe's values does not rank probes by expression. Use the mean of all probes annotated to the gene.
med = mat.median(axis=1).abs().max()
if med > 1e-5:
    raise SystemExit(f"GSE19018: series matrix no longer probe-centered (max |median| {med})")
best = pm.groupby("sym")[ti].mean().reindex(GENES)
if best.isna().any().any():
    raise SystemExit("GSE19018: gene without a GPL570 probe")
probe_rows = []
for lab, cls, y0, y1 in [("IMR-90 replicative", "fib_sen", r"Young cells \(PD 30\) under 20%", r"Senescent cells \(PD 48\) under 20%"),
                         ("IMR-90 old non-senescent (3% oxygen)", "other", r"Young cells \(PD 30\) under 3%",
                          r"Old cells \(nonsenescent; PD 53\) under 3%")]:
    c0, c1 = [c for c in ti if re.match(y0, c)], [c for c in ti if re.match(y1, c)]
    add("GSE19018", lab, cls, best, c0, c1)
    for pid, r in pm.iterrows():
        probe_rows.append(dict(contrast=lab, gene=r["sym"], probe=pid, n_probes=int((pm.sym == r["sym"]).sum()),
                               change=r[c1].mean() - r[c0].mean()))
pd.DataFrame(probe_rows).sort_values(["contrast", "gene", "probe"]).to_csv(
    RES / "gse19018_probes.tsv", sep="\t", index=False, float_format="%.6f")

R = pd.DataFrame(rows)
R.to_csv(RES / "rna_contrasts.tsv", sep="\t", index=False, float_format="%.6f")
pd.DataFrame(fp_rows).to_csv(RES / "footprint_counts.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(R[["dataset", "contrast", "cls", "n_ctrl", "n_case", "B3_B2", "VL_V", "IGIP", "PAFAH1B3", "PAFAH1B2", "VAT1L", "VAT1"]]
      .round(3).to_string())
print("fibroblast senescence contrasts:", int((R.cls == "fib_sen").sum()))
