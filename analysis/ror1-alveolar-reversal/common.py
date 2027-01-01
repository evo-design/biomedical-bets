"""Shared settings for the ror1-alveolar-reversal analysis: paths and small helpers."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "ror1-alveolar-reversal"
IN = DATA / SLUG
AN = REPO / "analysis" / SLUG
RES = AN / "results"
RES.mkdir(parents=True, exist_ok=True)


def log(*a):
    print(*a, flush=True)


def cpm(counts, total):
    """Pooled counts per million: summed counts over summed library sizes."""
    total = float(total)
    return float("nan") if total == 0 else 1e6 * float(counts) / total
