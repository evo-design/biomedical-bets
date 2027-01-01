"""Shared paths for analysis/alzheimer-array-sex-labels (no network)."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA as _DATA  # noqa: E402

SLUG = "alzheimer-array-sex-labels"
D = _DATA / SLUG
RES = HERE / "results"
RES.mkdir(exist_ok=True)
