"""Shared paths and helpers for alk2-hepatocyte-ratio."""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "alk2-hepatocyte-ratio"
D = DATA / SLUG          # downloads and caches
RES = HERE / "results"   # small result tables (committed)
RES.mkdir(exist_ok=True)


def share(a, b):
    """A / (A + B); NaN when both are zero or missing."""
    try:
        tot = float(a) + float(b)
    except (TypeError, ValueError):
        return float("nan")
    return float(a) / tot if tot > 0 else float("nan")
