"""Shared paths and helpers for analysis/hox-methylation-lifespan."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "hox-methylation-lifespan"
DL = DATA / SLUG / "dl"          # downloads (fetch_data.sh)
WORK = DATA / SLUG / "work"      # sample metadata table and the beta matrix as parquet (not in git)
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
TOP = 500                        # size of the top list of CpGs positively associated with lifespan
NSIM = 100                       # traits simulated on the tree per null
SEED = 1871


def write_tsv(df, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False, lineterminator="\n", float_format="%.6g")
    print(f"wrote {path.relative_to(REPO)} ({len(df)} rows)", flush=True)
