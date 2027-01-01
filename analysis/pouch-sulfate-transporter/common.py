"""Shared paths and helpers for the pouch-sulfate-transporter analysis."""
import gzip
import io
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "pouch-sulfate-transporter"
D = DATA / SLUG
GEO = D / "geo"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

# GPL6244 transcript clusters for the genes used by name (checked against GPL6244.annot in 01_bulk.py)
PROBES = {"SLC13A1": "8142628", "SLC10A2": "7972692", "FABP6": "8109629"}
INFLAMED = ["AP", "CP", "CDL"]          # acute pouchitis, chronic pouchitis, Crohn's-like disease of the pouch
NONINFLAMED = ["FAP", "NP"]             # familial adenomatous polyposis, ulcerative colitis without pouchitis


def read_series(path, table=True):
    """Parse a GEO series matrix: returns (sample metadata DataFrame indexed by GSM, expression DataFrame or None).
    Characteristics 'key: value' become columns named by key."""
    meta, chars, rows = {}, [], []
    with gzip.open(path, "rt") as f:
        intable = False
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                if not table:
                    break
                intable = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if intable:
                rows.append(line)
                continue
            if line.startswith("!Sample_"):
                k, *v = line.rstrip("\n").split("\t")
                v = [x.strip('"') for x in v]
                if k == "!Sample_characteristics_ch1":
                    chars.append(v)
                else:
                    meta.setdefault(k[8:], v)
    m = pd.DataFrame({k: meta[k] for k in ("geo_accession", "title", "source_name_ch1") if k in meta})
    for c in chars:
        keys = {x.split(":", 1)[0].strip() for x in c if ":" in x}
        if len(keys) != 1:
            raise ValueError(f"characteristics row with mixed keys {sorted(keys)[:5]} in {path}")
        m[keys.pop()] = [x.split(":", 1)[1].strip() if ":" in x else "" for x in c]
    m = m.set_index("geo_accession")
    X = None
    if table:
        X = pd.read_csv(io.StringIO("".join(rows)), sep="\t", index_col=0)
        X.columns = [c.strip('"') for c in X.columns]
        X.index = [str(i).strip('"') for i in X.index]
        if list(X.columns) != list(m.index):
            raise ValueError(f"matrix columns do not match sample order in {path}")
    return m, X


def gpl6244_symbols():
    """Transcript cluster ID -> gene symbol for clusters with exactly one symbol in the GEO annotation."""
    ids = {}
    with gzip.open(GEO / "GPL6244.annot.gz", "rt") as f:
        on = False
        for line in f:
            if line.startswith("!platform_table_begin"):
                on = True
                header = next(f).rstrip("\n").split("\t")
                if header[:3] != ["ID", "Gene title", "Gene symbol"]:
                    raise ValueError(f"unexpected GPL6244.annot header {header[:3]}")
                continue
            if line.startswith("!platform_table_end"):
                break
            if on:
                p = line.rstrip("\n").split("\t")
                if len(p) > 2 and p[2] and "///" not in p[2]:
                    ids[p[0]] = p[2]
    return pd.Series(ids)


def gpl6244_unannotated():
    """Transcript cluster IDs with no gene symbol (used as an array background reference)."""
    out = []
    with gzip.open(GEO / "GPL6244.annot.gz", "rt") as f:
        on = False
        for line in f:
            if line.startswith("!platform_table_begin"):
                on = True
                next(f)
                continue
            if line.startswith("!platform_table_end"):
                break
            if on:
                p = line.rstrip("\n").split("\t")
                if len(p) < 3 or not p[2]:
                    out.append(p[0])
    return out


def sign_summary(x):
    """Counts of declines and rises, mean, median, two-sided exact sign test, and a t-based 95% CI of the mean."""
    x = np.asarray(x, dtype=float)
    if len(x) == 0:
        raise ValueError("empty input to sign_summary")
    dn, up = int((x < 0).sum()), int((x > 0).sum())
    p = stats.binomtest(dn, dn + up, 0.5).pvalue if dn + up else 1.0
    m = float(np.mean(x))
    if len(x) > 1:
        se = float(np.std(x, ddof=1) / np.sqrt(len(x)))
        t = stats.t.ppf(0.975, len(x) - 1)
        ci = [m - t * se, m + t * se]
    else:
        ci = [float("nan"), float("nan")]
    return {"n": int(len(x)), "down": dn, "up": up, "ties": int(len(x) - dn - up), "mean": m,
            "median": float(np.median(x)), "sign_p": float(p), "ci95": ci}


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def dump(obj, path):
    with open(path, "w") as f:
        json.dump(clean(obj), f, indent=1, sort_keys=True)
        f.write("\n")
