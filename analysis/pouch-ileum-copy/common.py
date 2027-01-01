"""Shared paths and labels for analysis/pouch-ileum-copy."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA as _DATA  # noqa: E402

SLUG = "pouch-ileum-copy"
DATA = _DATA / SLUG
GEO = DATA / "geo"
RAW = GEO / "raw"
WORK = DATA / "work"
RES = HERE / "results"
FIG = HERE / "figures"

COUNTS = GEO / "GSE246987_counts.txt.gz"
META = GEO / "GSE246987_metadata.txt.gz"

COPY_BLOCK = "pouch_cdp_1"      # merged block that repeats another block
SOURCE_BLOCK = "ileum_cdp_1"    # the block it repeats
POUCH_FILE = "GSM7881818_CDP_pouch1"  # participant cdp_1's deposited pouch RNA library
ILEUM_FILE = "GSM7881819_CDP_ileum1"  # participant cdp_1's deposited ileum RNA library

# Author cluster labels grouped into the paper's five major compartments (15 T/ILC, 6 B/plasma, 7 MNP, 7 epithelial,
# 6 stromal subsets) plus the small mast and endothelial populations. Spelling follows the GEO metadata.
COMPARTMENTS = {
    "T/ILC": ["CD69- CD8 T cells", "ILC3", "KLRG1+ CD8 T cells", "NK cells", "Tcm", "Tfh", "Th17", "Th17-reg", "Treg",
              "antigen-experienced Th0 cells", "expanded antigen-experienced CD8 T cells", "naive CD8 T cells",
              "resting naive CD4 T cells", "th17-primed CD4 T cells", "proliferating"],
    "B/plasma": ["activated B cells", "memory B cells", "naive B cells", "plasma cells", "plasmablasts",
                 "preplasma memory B cells"],
    "MNP": ["cDC1", "cDC2", "chemokine-secreting macrophages", "inflammatory monocytes", "macrophages", "mature cDC2s",
            "neutrophils"],
    "epithelial": ["Absorptive enterocytes", "BEST4+ epithelial cells", "Crypt cells", "Goblet cells", "Paneth cells",
                   "Tuft cells", "enterocytes"],
    "stromal": ["ABCA8+ fibroblasts", "PDGFRAhi fibroblasts", "enteric glial cells", "inflammatory fibroblasts",
                "myofibroblasts", "smooth mucle"],
    "mast/endothelial": ["Mast cells", "Endothelial cells"],
}
# Totals shown in Figure 3B of the paper (GEO cluster names; "TOTAL_B" excludes plasma cells)
TOTALS = {"TOTAL_T_ILC": COMPARTMENTS["T/ILC"], "TOTAL_B": COMPARTMENTS["B/plasma"][:3] + COMPARTMENTS["B/plasma"][4:],
          "TOTAL_MNP": COMPARTMENTS["MNP"], "TOTAL_EPI": COMPARTMENTS["epithelial"], "TOTAL_STR": COMPARTMENTS["stromal"]}

# The 10 pouch populations starred in Figure 3B (CDP vs normal pouch, Mann-Whitney U), plus total MNPs, which the
# text calls significantly elevated in both tissues. The three T-cell entries (Treg, Th17, proliferating) come from the
# stars of the T cells and ILCs panel, whose printed means are illegible and are not in published_values.tsv.
STARRED_POUCH = ["Treg", "Th17", "proliferating", "plasma cells", "macrophages", "chemokine-secreting macrophages",
                 "inflammatory monocytes", "inflammatory fibroblasts", "Goblet cells", "BEST4+ epithelial cells"]
PRESPECIFIED_POUCH = STARRED_POUCH + ["TOTAL_MNP"]


def block_parts(block):
    """'pouch_cdp_1' -> ('pouch', 'cdp', '1')."""
    t, c, i = block.split("_")
    return t, c, i


def file_key(name):
    """Per-sample file stem -> merged block name, e.g. 'GSM7881818_CDP_pouch1' -> 'pouch_cdp_1'."""
    import re
    m = re.match(r"GSM\d+_(CTR|CDP)_(pouch|ileum)(\d)", name, re.I)
    if not m:
        raise ValueError(name)
    cond = {"ctr": "ctrl", "cdp": "cdp"}[m.group(1).lower()]
    return f"{m.group(2).lower()}_{cond}_{m.group(3)}"
