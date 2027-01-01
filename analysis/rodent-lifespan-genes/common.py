"""Shared paths and helpers for analysis/rodent-lifespan-genes."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "rodent-lifespan-genes"
DL = DATA / SLUG / "dl"          # downloads (fetch_data.sh)
WORK = DATA / SLUG / "work"      # extracted per-sample Salmon tables
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
TISSUES = ["Brain", "Heart", "Kidney", "Liver", "Lung", "Skin"]
BMR_TISSUES = ["Kidney", "Liver", "Lung", "Skin"]   # tissues with blind mole rat samples in GSE181413
RHO, Q = 0.4, 0.05                                   # the published rule: |Spearman rho| > 0.4 and BH-adjusted p < 0.05
NSIM = 200
SEED = 1870


def write_tsv(df, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False, lineterminator="\n", float_format="%.6g")
    print(f"wrote {path.relative_to(REPO)} ({len(df)} rows)", flush=True)
