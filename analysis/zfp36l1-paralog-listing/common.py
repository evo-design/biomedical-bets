"""Shared paths for analysis/zfp36l1-paralog-listing (inputs come from shared/paths.py)."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA as _DATA, PUBLIC, REPO  # noqa: E402

SLUG = "zfp36l1-paralog-listing"
DATA = _DATA / SLUG
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
RES.mkdir(exist_ok=True)
L1_ALIASES = ["ZFP36L1", "TIS11B", "BRF1", "BERG36", "ERF1", "ERF-1", "cMG1"]
L2_ALIASES = ["ZFP36L2", "TIS11D", "BRF2", "ERF2", "ERF-2"]
