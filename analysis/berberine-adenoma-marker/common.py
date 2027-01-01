"""Shared settings for analysis/berberine-adenoma-marker.

Panels of Wu et al. 2023 (Advanced Science 10:e2202642, PMC9811437) read in this analysis, with the printed values that
the checks compare against. Pixel boxes refer to the images embedded in the two PDFs (Fig. 6: 2050 x 1703 px at
300 ppi; Supporting Information Fig. S6: 1269 x 1366 px at 220 ppi), extracted by 01_extract_figures.py.
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import REPO, DATA  # noqa: E402

SLUG = "berberine-adenoma-marker"
D = DATA / SLUG
RAW = D / "raw"
IMG = D / "img"
OVER = D / "overlays"
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

# Printed values (read from the figure images and legends; see 06_documents.py for the text checks).
PRINTED = {
    "6A_r": -0.5463, "6A_p": 0.0018, "6A_n_stated": 30,      # berberine scatter, NNMT vs DNMT1
    "S6M_r": -0.4403, "S6M_p": 0.0103, "S6M_n_stated": 32,   # placebo scatter, NNMT vs DNMT1
    "6B_p": 0.0498, "6C_p": 0.0084,                          # berberine violins, NNMT and DNMT1, Rec vs Non-rec
    "6E_p": 0.1300, "6F_p": 0.2630,                          # placebo violins
}

# Panel geometry: image, box (x0, x1, y0, y1) holding the axes, tick marks and marks; tick values bottom->top
# (y) and left->right (x). Violin panels: arm and marker; Rec is the left column, Non-rec the right one.
PANELS = {
    "6A": dict(img="fig6", box=(100, 600, 95, 480), kind="scatter", arm="berberine",
               xticks=[0.0, 0.5, 1.0, 1.5, 2.0], yticks=[0.0, 0.5, 1.0, 1.5]),
    "6B": dict(img="fig6", box=(800, 1310, 60, 460), kind="violin", arm="berberine", marker="NNMT",
               yticks=[0.0, 0.5, 1.0, 1.5, 2.0]),
    "6C": dict(img="fig6", box=(1540, 2040, 60, 460), kind="violin", arm="berberine", marker="DNMT1",
               yticks=[0.0, 0.5, 1.0, 1.5]),
    "6E": dict(img="fig6", box=(1490, 2040, 640, 1035), kind="violin", arm="placebo", marker="NNMT",
               yticks=[0.0, 1.0, 2.0, 3.0]),
    "6F": dict(img="fig6", box=(1490, 2040, 1185, 1600), kind="violin", arm="placebo", marker="DNMT1",
               yticks=[0.0, 1.0, 2.0, 3.0]),
    "S6M": dict(img="figS6", box=(395, 645, 1148, 1335), kind="scatter", arm="placebo",
                xticks=[0.0, 0.5, 1.0, 1.5, 2.0], yticks=[0.0, 0.5, 1.0, 1.5, 2.0]),
}
VIOLIN_OF = {("berberine", "NNMT"): "6B", ("berberine", "DNMT1"): "6C",
             ("placebo", "NNMT"): "6E", ("placebo", "DNMT1"): "6F"}
SCATTER_OF = {"berberine": "6A", "placebo": "S6M"}

# Parent trial (Chen et al. 2020, full analysis set): recurrences / analyzed, per arm.
TRIAL = {"berberine": (155, 429), "placebo": (216, 462)}


def load_rgb(name):
    from PIL import Image
    return np.asarray(Image.open(IMG / f"{name}_rgb.png").convert("RGB")).astype(int)


def write_json(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        json.dump(obj, f, indent=1, sort_keys=True)
        f.write("\n")


def prism_quartiles(v):
    """Quartiles as GraphPad Prism computes them: the (n+1)p order statistic, linearly interpolated."""
    v = np.sort(np.asarray(v, float))
    n = len(v)

    def pct(p):
        h = min(max((n + 1) * p - 1, 0), n - 1)
        lo = int(np.floor(h))
        return v[lo] + (h - lo) * (v[min(lo + 1, n - 1)] - v[lo])
    return np.array([pct(0.25), pct(0.5), pct(0.75)])
