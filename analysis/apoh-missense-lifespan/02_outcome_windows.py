"""Step 2 (SLURM, with step 1): keep the APOH window (GRCh37 chr17:64,090,000-64,450,000) of the two whole-genome
longevity files, the Timmers et al. 2019 parental lifespan GWAS and the Deelen et al. 2019 90th-percentile longevity
GWAS. Outputs: results/timmers_apoh_window.tsv and results/deelen_apoh_window.tsv (columns as in the source files).
"""
import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import DL, RES, write_tsv  # noqa: E402

LO, HI = 64_090_000, 64_450_000


def window(path, chrom_col, pos_col, split=None):
    rows = []
    with gzip.open(path, "rt") as fh:
        hdr = fh.readline().rstrip("\t\n").split(split)
        ic, ip = hdr.index(chrom_col), hdr.index(pos_col)
        for line in fh:
            p = line.rstrip("\n").split(split)
            if p[ic] == "17" and LO <= int(p[ip]) <= HI:
                rows.append(p[:len(hdr)])
    if not rows:
        raise SystemExit(f"no rows in the APOH window of {path}")
    return pd.DataFrame(rows, columns=hdr)


tim = window(DL / "timmers2019" / "lifegen_phase2_bothpl_alldr_2017_09_18.tsv.gz", "chr", "pos", "\t")
write_tsv(tim.sort_values(["pos", "a1", "a0"]), RES / "timmers_apoh_window.tsv")
dee = window(DL / "deelen2019" / "Results_90th_percentile.txt.gz", "Chr", "Position")
dee["_pos"] = dee["Position"].astype(int)
write_tsv(dee.sort_values(["_pos", "EA", "NEA"]).drop(columns="_pos"), RES / "deelen_apoh_window.tsv")
