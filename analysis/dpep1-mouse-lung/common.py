"""Shared settings for the dpep1-mouse-lung analysis: paths and small helpers."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "dpep1-mouse-lung"
IN = DATA / SLUG
AN = REPO / "analysis" / SLUG
RES = AN / "results"
RES.mkdir(parents=True, exist_ok=True)


def log(*a):
    print(*a, flush=True)
