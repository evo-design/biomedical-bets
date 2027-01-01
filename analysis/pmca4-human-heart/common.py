"""Shared paths and helpers for pmca4-human-heart."""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "pmca4-human-heart"
D = DATA / SLUG          # downloads and caches
RES = HERE / "results"   # small result tables (committed)
RES.mkdir(exist_ok=True)


def share(a4, a1):
    """PMCA4 share = ATP2B4 / (ATP2B4 + ATP2B1); NaN when both are zero or missing."""
    try:
        tot = float(a4) + float(a1)
    except (TypeError, ValueError):
        return float("nan")
    return float(a4) / tot if tot > 0 else float("nan")
