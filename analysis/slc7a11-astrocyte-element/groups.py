"""Shared definitions for analysis/slc7a11-astrocyte-element: atlas location, windows and population groups.

Population groups are built from the atlas observation table (one row per matrix column: a cell population of one
source library). Text matching follows the labels used by the source studies:
  astrocyte      cell type contains "astro" (or starts with ASCT/ASCNT, the astrocyte labels of the largest brain
                 study), excluding "gastro", retina, and malignant or astrocyte-like tumour labels
  brain          tissue matches a list of brain-region words and does not name kidney, lung, or liver (whose labels
                 also use "cortex" and "lobe")
  eye            tissue names the retina, eye, optic nerve, or macula
  periphery      primary healthy reference populations outside brain and eye
In the atlas freeze used here, every tissue label matched by neither rule lies outside the central nervous system
and eye.
A population is deep when it has at least 2 million insertions. CPM = 1e6 x insertions in a window / insertions of
the population.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import ATLAS, DATA, PUBLIC  # noqa: E402,F401

ATLAS_V2 = ATLAS / "atlas" / "v2"
RESULTS = HERE / "results"
WORK = DATA / "slc7a11-astrocyte-element"

ELEMENT = "chr4:138320802-138321314"      # the SLC7A11-proximal element (atlas window id)
FAT3_ELEMENT = "chr11:92245826-92246338"   # FAT3-locus window used to show a study-wide coverage gap
BIG_STUDY = "GSE244618"                    # the largest healthy brain study (source family id)
DEEP = 2e6
ON = 2.0                                   # CPM threshold used for "open"
CONTROL_GENES = ["SLC7A11", "GFAP", "AQP4", "ALDH1L1", "SLC1A2", "ALB", "APOA1", "GAPDH", "ACTB"]
LOCUS_FLANK = 300_000                      # bases either side of the element for the locus view

BRAIN_RE = (r"brain|cortex|cortical|cerebr|hippocamp|substantia|caudate|putamen|thalam|cerebell|gyrus|lobe|midbrain|"
            r"striat|nigra|pons|medulla|amygdala|hypothal|spinal cord|white matter|nucleus accumbens|globus|claustrum|"
            r"insula|entorhinal|cingulate|forebrain|neocortex|brodmann|encephalon")
NON_BRAIN_RE = r"kidney|renal|lung|liver|hepat"   # "cortex of kidney", "lower lobe of left lung", "right lobe of liver"
EYE_RE = r"retina|eye|optic|macula"
OBS_COLS = ["study_id", "family", "tissue", "cell_type", "disease", "role", "scope", "insertions", "n_cells",
            "donor_key"]


def load_obs():
    obs = pd.read_csv(ATLAS_V2 / "observations.tsv", sep="\t", low_memory=False, usecols=OBS_COLS)
    obs.index = pd.RangeIndex(len(obs))
    return obs


def masks(obs):
    """Boolean numpy masks over matrix columns."""
    ct = obs["cell_type"].astype(str)
    ti = obs["tissue"].astype(str)
    fam = obs["family"].astype(str)
    role = obs["role"].astype(str)
    scope = obs["scope"].astype(str)
    astro = ((ct.str.contains("astro", case=False) | ct.str.match(r"(?i)^(asct|ascnt)"))
             & ~ct.str.contains("gastro", case=False) & ~ti.str.contains("retina", case=False)
             & ~ct.str.contains("malignant|AC-like", case=False))
    brain = ti.str.contains(BRAIN_RE, case=False) & ~ti.str.contains(NON_BRAIN_RE, case=False)
    eye = ti.str.contains(EYE_RE, case=False)
    hp = (scope == "primary") & (role == "healthy_reference")
    periph = hp & ~brain & ~eye
    m = {
        "astro": astro, "brain": brain, "eye": eye, "healthy_primary": hp, "periph": periph,
        "liver": periph & ti.str.contains("liver", case=False),
        "nerve": periph & ti.str.contains("nerve", case=False),
        "myeloid": periph & ct.str.contains("macroph|monocyt|myeloid|dendrit|kupffer", case=False),
        "big_study": fam == BIG_STUDY,
        "deep": obs["insertions"].astype(float) >= DEEP,
    }
    return {k: np.asarray(v.values, dtype=bool) for k, v in m.items()}


def group_labels(obs):
    """One label per matrix column ('' = not used). Later assignments win, so the order matters."""
    m = masks(obs)
    role = obs["role"].astype(str).values
    g = np.full(len(obs), "", dtype=object)
    non_brain = ~m["brain"] & ~m["eye"]
    g[(role == "noncancer_disease") & non_brain] = "periph_disease"
    g[(role == "tumor_nonmalignant") & non_brain] = "periph_tumor_nonmalignant"
    g[(role == "malignant") & non_brain] = "malignant_nonbrain"
    g[m["healthy_primary"] & m["brain"] & ~m["astro"]] = "brain_other_healthy"
    g[m["periph"]] = "periph"
    g[m["astro"] & (role == "developmental_reference")] = "astro_developmental"
    g[m["astro"] & (role == "tumor_nonmalignant")] = "astro_glioma"
    g[m["astro"] & (role == "noncancer_disease")] = "astro_disease"
    g[m["astro"] & m["healthy_primary"] & ~m["big_study"]] = "astro_healthy_other"
    g[m["astro"] & m["healthy_primary"] & m["big_study"]] = "astro_healthy_big"
    return g


def auroc(pos, neg):
    """Area under the ROC curve for pos > neg, ties counted one half (Mann-Whitney U / (n1 n0))."""
    from scipy.stats import rankdata
    pos = np.asarray(pos, float)
    neg = np.asarray(neg, float)
    r = rankdata(np.r_[pos, neg])
    u = r[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2
    return float(u / (len(pos) * len(neg)))
