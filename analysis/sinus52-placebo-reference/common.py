"""Shared loaders for sinus52-placebo-reference.

Inputs (data/sinus52-placebo-reference/, fetched by fetch_data.sh):
  GSE267331_series_matrix.txt.gz        GEO series matrix of the SINUS-52 nasal brushings (GPL570, 172 arrays)
  GPL570.annot.gz                       GEO annotation of the array platform (probe to gene symbol, chromosome)
  1-s2.0-S0091674924006067-mmc5.xlsx    Table E4 of Gayvert et al. 2024 (journal supplement)
  GSE19182_series_matrix.txt.gz         GEO series of IL-4, IL-13, and IFN-gamma treated nasal epithelial cells
  GPL6244.annot.gz                      GEO annotation of that platform

Participant and sample identifiers are used in memory only. Files written to results/ carry aggregate statistics
or probe-level values, never participant or sample identifiers.
"""
import gzip
import io
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "sinus52-placebo-reference"
D = DATA / SLUG
WORK = D / "work"            # internal intermediates (gitignored; may hold pair labels)
RES = HERE / "results"
FIG = HERE / "figures"
TOL = 0.005 + 1e-9           # Table E4 prints two decimals



def read_series_matrix(path):
    """Return (expression DataFrame probes x samples, dict of !Sample_ rows, dict of !Series_ rows)."""
    sample_rows, series_rows, tab = {}, {}, []
    with gzip.open(path, "rt") as fh:
        in_tab = False
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                in_tab = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_tab:
                tab.append(line)
                continue
            parts = line.rstrip("\n").split("\t")
            vals = [p.strip('"') for p in parts[1:]]
            if parts[0].startswith("!Sample_"):
                sample_rows.setdefault(parts[0], []).append(vals)
            elif parts[0].startswith("!Series_"):
                series_rows.setdefault(parts[0], []).append(vals)
    expr = pd.read_csv(io.StringIO("".join(tab)), sep="\t", index_col=0)
    expr.index = expr.index.astype(str).str.strip('"')
    expr.index.name = "probe"
    expr.columns = [c.strip('"') for c in expr.columns]
    return expr.astype(float), sample_rows, series_rows


def load_sinus():
    """Expression (54,675 probes x 172 arrays) and sample sheet (arm, subject, visit in pre/post/early)."""
    expr, srows, series = read_series_matrix(D / "GSE267331_series_matrix.txt.gz")
    gsm = srows["!Sample_geo_accession"][0]
    info = {}
    for row in srows["!Sample_characteristics_ch1"]:
        key = row[0].split(":")[0].strip()
        info[key] = [v.split(":", 1)[1].strip() for v in row]
    s = pd.DataFrame(info, index=gsm)
    s = s.rename(columns={"treatment": "arm", "subject id": "subject", "time": "visit_label"})
    s["visit"] = s["visit_label"].map({"Pre-Treatment": "pre", "Post-Treatment": "post", "Early Termination": "early"})
    assert s["visit"].notna().all()
    assert list(expr.columns) == list(s.index)
    return expr, s, series


def load_gpl570():
    """Probe annotation: gene symbol (may hold several separated by ///) and chromosome annotation text."""
    with gzip.open(D / "GPL570.annot.gz", "rt") as fh:
        lines = fh.readlines()
    start = next(i for i, l in enumerate(lines) if l.startswith("ID\t"))
    end = next((i for i, l in enumerate(lines) if l.startswith("!platform_table_end")), len(lines))
    a = pd.read_csv(io.StringIO("".join(lines[start:end])), sep="\t", dtype=str,
                    usecols=["ID", "Gene symbol", "Chromosome annotation"])
    a.columns = ["probe", "symbol", "chrom"]
    a = a.set_index("probe")
    a["symbol"] = a["symbol"].fillna("")
    a["chrom"] = a["chrom"].fillna("")
    return a


def symbols_of(sym):
    return [x.strip() for x in sym.split("///") if x.strip()] if isinstance(sym, str) else []


def load_e4():
    """Table E4 rows with spreadsheet row number. Columns: probe, gene, drug, q_drug, placebo, dfc, p, endotype."""
    x = pd.read_excel(D / "1-s2.0-S0091674924006067-mmc5.xlsx", header=None, engine="openpyxl")
    hdr = next(i for i in range(10) if str(x.iloc[i, 0]).strip() == "Probe")
    assert list(x.iloc[hdr, :8]) == ["Probe", "Gene", "logFC.dupi", "q.dupi", "logFC.pbo", "dFC", "dFC.p",
                                     "Endotype Signature"], list(x.iloc[hdr, :8])
    e = x.iloc[hdr + 1:, :8].copy()
    e.columns = ["probe", "gene", "drug", "q_drug", "placebo", "dfc", "p", "endotype"]
    e["row"] = e.index + 1                       # 1-based spreadsheet row
    e = e[e["probe"].notna() & e["gene"].notna()].copy()
    for c in ["drug", "q_drug", "placebo", "dfc", "p"]:
        e[c] = pd.to_numeric(e[c], errors="coerce")
    e["probe"] = e["probe"].astype(str).str.strip()
    e["gene"] = e["gene"].astype(str).str.strip()
    return e.reset_index(drop=True)


def pairs_of(s):
    """Complete pre/post pairs, sorted by arm then subject: columns subject, arm, pre, post, early (or None)."""
    out = []
    for (arm, subj), g in s.groupby(["arm", "subject"], sort=True):
        v = {}
        for gsm, visit in zip(g.index, g["visit"]):
            assert visit not in v, (subj, visit)
            v[visit] = gsm
        if "pre" in v and "post" in v:
            out.append((subj, arm, v["pre"], v["post"], v.get("early")))
    return pd.DataFrame(out, columns=["subject", "arm", "pre", "post", "early"])


def write_tsv(df, name, **kw):
    RES.mkdir(parents=True, exist_ok=True)
    p = RES / name
    df.to_csv(p, sep="\t", index=False, **kw)
    return p
