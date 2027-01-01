"""Stream the sheets this analysis needs from the two public supplementary workbooks of Bader et al. 2026 (Cell) into
pickles under DATA/ms-panel-ocb/parsed/.

Table S1 (mmc2.xlsx): 'sample annotations' (clinical record per sample) and 'Stellar disc + rep' (the 22-peptide targeted
panel plus spare peptides, one column per Stellar run). Table S7 (mmc8.xlsx): the per-sample SHAP values of the authors'
final Stellar and Astral models in the replication cohort, and their deposited ROC AUC tables.

Wide abundance sheets are kept as one row per feature with the run columns as float64. openpyxl read-only mode streams
the rows, so memory stays well under 1 GB."""
import sys
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

RAW = DATA / "ms-panel-ocb" / "raw"
OUT = DATA / "ms-panel-ocb" / "parsed"
OUT.mkdir(parents=True, exist_ok=True)

# (workbook, sheet title, output name, number of leading metadata columns for wide sheets or None for plain tables)
SHEETS = [
    ("mmc2.xlsx", "sample annotations", "annotations", None),
    ("mmc2.xlsx", "Stellar disc + rep", "stellar", 7),
    ("mmc8.xlsx", "MarkerPanel_SHAP_Stellar_rep", "shap_stellar_rep", None),
    ("mmc8.xlsx", "MarkerPanel_SHAP_Astral_rep", "shap_astral_rep", None),
    ("mmc8.xlsx", "MarkerPanel_SHAP_Stellar_disc", "shap_stellar_disc", None),
    ("mmc8.xlsx", "ROC AUC_Stellar_rep", "roc_stellar_rep", None),
    ("mmc8.xlsx", "ROC AUC_Astral_rep", "roc_astral_rep", None),
]


def header(row):
    return [str(h) if h is not None else f"col{j}" for j, h in enumerate(row)]


def read_sheet(ws, nmeta):
    it = ws.iter_rows(values_only=True)
    cols = header(next(it))
    if nmeta is None:
        rows = [r for r in it]
        if not rows:
            raise ValueError(f"sheet {ws.title!r} has no data rows")
        return pd.DataFrame(rows, columns=cols)
    meta, vals = [], []
    for r in it:
        meta.append(r[:nmeta])
        vals.append(np.array([np.nan if v is None else float(v) for v in r[nmeta:]], dtype=float))
    if not meta:
        raise ValueError(f"sheet {ws.title!r} has no data rows")
    m = pd.DataFrame(meta, columns=cols[:nmeta])
    v = pd.DataFrame(np.vstack(vals), columns=cols[nmeta:])
    return pd.concat([m, v], axis=1)


by_book = {}
for book, title, name, nmeta in SHEETS:
    by_book.setdefault(book, []).append((title, name, nmeta))
for book, items in by_book.items():
    wb = openpyxl.load_workbook(RAW / book, read_only=True, data_only=True)
    for title, name, nmeta in items:
        df = read_sheet(wb[title], nmeta)
        df.to_pickle(OUT / f"{name}.pkl")
        print(f"{book} {title!r} -> {name}.pkl {df.shape}", flush=True)
    wb.close()
