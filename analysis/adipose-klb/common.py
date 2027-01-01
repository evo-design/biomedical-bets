"""Shared paths, gene panels and statistics for the adipose-klb analysis."""
import gzip
import io
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA  # noqa: E402

SLUG = "adipose-klb"
A = REPO / "analysis" / SLUG
RES = A / "results"
FIG = A / "figures"
IN = DATA / SLUG
GEO = IN / "geo"
WORK = IN / "work"
RES.mkdir(parents=True, exist_ok=True)

# Structural adipocyte genes (stable markers of adipocyte content) and the lipogenic, nutrient-responsive programme
STRUCT = ["ADIPOQ", "PLIN1", "FABP4", "PLIN4", "CIDEC", "LIPE", "PNPLA2", "GPD1", "CD36", "LPL", "PPARG", "CIDEA"]
ADI3 = ["ADIPOQ", "PLIN1", "FABP4"]
LIPO = ["SLC2A4", "FASN", "SCD", "ACACA", "ELOVL6", "DGAT2", "LEP"]
IMMUNE = ["PTPRC", "CD68", "CD163"]
EXTRA = ["KLB", "FGFR1", "PDGFRA", "DCN", "PECAM1"]
PANEL = sorted(set(STRUCT + LIPO + IMMUNE + EXTRA))

N_BOOT = 20000
SEED = 20261225


def boot_ci(x, stat=np.median, n=N_BOOT, seed=SEED):
    """Percentile bootstrap 95% CI of a one-sample statistic over people (fixed seed per call)."""
    x = np.asarray(x, float)
    rng = np.random.default_rng(seed)
    b = stat(x[rng.integers(0, len(x), (n, len(x)))], axis=1)
    return [float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))]


def summ(x):
    """Paired-change summary: n, median, bootstrap CI, counts down and up, Wilcoxon signed-rank P, mean."""
    x = np.asarray(x, float)
    x = x[~np.isnan(x)]
    lo, hi = boot_ci(x)
    p = float(stats.wilcoxon(x).pvalue) if len(x) > 5 else float("nan")
    return {"n": int(len(x)), "median": float(np.median(x)), "lo": lo, "hi": hi,
            "n_down": int((x < 0).sum()), "n_up": int((x > 0).sum()), "p": p, "mean": float(x.mean())}


def read_series_matrix(path):
    """GEO series matrix -> (expression DataFrame probes x GSM, sample metadata DataFrame indexed by GSM).
    Characteristics 'key: value' become columns named by key."""
    meta = {}
    rows = []
    with gzip.open(path, "rt", errors="replace") as fh:
        inside = False
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                inside = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if inside:
                rows.append(line)
            elif line.startswith("!Sample_"):
                p = line.rstrip("\n").split("\t")
                key = p[0][len("!Sample_"):]
                vals = [v.strip('"') for v in p[1:]]
                if key.startswith("characteristics"):
                    k = next((v.split(": ", 1)[0] for v in vals if ": " in v), key)
                    meta[f"{key}:{k}"] = [v.split(": ", 1)[1] if ": " in v else None for v in vals]
                elif key not in meta:
                    meta[key] = vals
    x = pd.read_csv(io.StringIO("".join(rows)), sep="\t", index_col=0)
    x.columns = [c.strip('"') for c in x.columns]
    x.index = x.index.astype(str).str.strip('"')
    m = pd.DataFrame(meta)
    m.index = m["geo_accession"].values
    assert list(m.index) == list(x.columns)
    x = x.apply(pd.to_numeric, errors="coerce")
    return x, m


def char(m, key):
    """Characteristics column by key (first match)."""
    cols = [c for c in m.columns if c.startswith("characteristics") and c.split(":", 1)[1] == key]
    assert cols, (key, list(m.columns))
    return m[cols[0]]


def read_platform_table(path, idcol, symcol):
    """GEO platform table (annot.gz or acc.cgi text view) -> Series probe ID -> gene symbol (single-gene probes)."""
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt", errors="replace") as fh:
        txt = fh.read()
    s = txt.find("table_begin")
    s = txt.find("\n", s) + 1
    e = txt.find("!platform_table_end")
    if e < 0:
        e = len(txt)
    tab = pd.read_csv(io.StringIO(txt[s:e]), sep="\t", dtype=str, low_memory=False)
    out = tab[[idcol, symcol]].dropna()
    out = out[~out[symcol].str.contains("///")]
    return out.set_index(idcol)[symcol].str.strip()


def gene_matrix(x, sym, how="mean"):
    """Collapse probes to genes (mean or median over probes mapped to one symbol)."""
    x = x.loc[x.index.intersection(sym.index)]
    g = x.groupby(sym.loc[x.index].values)
    return g.mean() if how == "mean" else g.median()


def subset_medians(delta, panel, target="KLB"):
    """Median over people of target minus the mean of each non-empty subset of the panel genes (people x genes)."""
    import itertools
    genes = [g for g in panel if g in delta.columns]
    meds = []
    for k in range(1, len(genes) + 1):
        for sub in itertools.combinations(genes, k):
            meds.append(np.nanmedian(delta[target].values - delta[list(sub)].mean(axis=1).values))
    meds = np.array(meds)
    return genes, meds


def dump(obj, path):
    def conv(o):
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, np.ndarray):
            return o.tolist()
        raise TypeError(type(o))
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=1, sort_keys=True, default=conv)
        fh.write("\n")
