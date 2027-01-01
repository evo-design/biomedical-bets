"""Shared paths and helpers for analysis/fly-atlas-age-runs."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "fly-atlas-age-runs"
DL = DATA / SLUG / "dl"          # downloads (fetch_data.sh)
WORK = DATA / SLUG / "work"      # decompressed h5ad files and pseudobulk matrices (not in git)
RES = HERE / "results"           # small result tables
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

SERIES = DL / "GSE218661_series_matrix.txt.gz"
H5AD_GZ = {p: DL / f"GSE218661_adata_{p}_S_v1.0.h5ad.gz" for p in ("head", "body")}
ROX = ["lncRNA:roX1", "lncRNA:roX2"]
MIN_CELLS_TYPE = 200     # cell types with at least this many cells from 30 to 70 days are modelled
MIN_CELLS_SAMPLE = 20    # a sample enters a cell type's pseudobulk with at least this many cells
MIN_SAMPLES = 8          # and a cell type needs at least this many such samples


def write_tsv(df, path):
    """Write a table with floats at 6 significant digits."""
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False, lineterminator="\n", float_format="%.6g")
    print(f"wrote {path.relative_to(REPO)} ({len(df)} rows)", flush=True)
