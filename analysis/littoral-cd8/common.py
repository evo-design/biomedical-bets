"""Shared paths and helpers for the littoral-cd8 analysis."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

SLUG = "littoral-cd8"
DL = DATA / SLUG / "dl"
RES = HERE / "results"
RES.mkdir(exist_ok=True)


def write_json(path, obj):
    """Write a JSON file with sorted keys and floats rounded to 6 significant digits."""
    def rnd(x):
        if isinstance(x, float):
            return float(f"{x:.6g}")
        if isinstance(x, dict):
            return {k: rnd(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)):
            return [rnd(v) for v in x]
        return x
    Path(path).write_text(json.dumps(rnd(obj), indent=1, sort_keys=True) + "\n")


def write_tsv(df, path):
    df.to_csv(path, sep="\t", index=False, float_format="%.6g")
