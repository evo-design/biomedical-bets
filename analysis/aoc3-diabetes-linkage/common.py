"""Shared paths, constants and helpers for analysis/aoc3-diabetes-linkage."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "aoc3-diabetes-linkage"
DL = DATA / SLUG / "dl"          # downloads (fetch_data.sh)
TAB = DATA / SLUG / "tables"     # extracts of the large inputs (step 1, SLURM)
RES = HERE / "results"           # small result tables
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

# GRCh38. rs650558 is the lead of the UK Biobank Pharma Proteomics Project (UKB-PPP) Olink AOC3 (VAP-1) pQTL; it lies
# in an intron of MLX. rs665268 (MLX p.Gln139Arg) leads the FinnGen type 2 diabetes signal in the region. Alleles are
# the FinnGen reference and alternative alleles; effects are given for the alternative allele.
LEAD = dict(rsid="rs650558", chrom="17", pos=42569024, ref="C", alt="T", vid="17_42569024_C_T", pos37=40721042)
TOP = dict(rsid="rs665268", chrom="17", pos=42570011, ref="A", alt="G", vid="17_42570011_A_G", pos37=40722029)
UKBPPP_AOC3 = "UKB_PPP_EUR_AOC3_Q16853_OID20389_v1"
FG_T2D = "FINNGEN_R12_T2D"
FG_COLS = ["chrom", "pos", "ref", "alt", "rsids", "nearest_genes", "pval", "mlogp", "beta", "sebeta", "af_alt",
           "af_alt_cases", "af_alt_controls"]


def write_tsv(df, path):
    """Write a table; integral float columns with values of 1000 or more (positions, counts) become integers and other
    floats keep 6 significant digits."""
    df = df.copy()
    for c in df.columns:
        if df[c].dtype.kind == "f":
            v = df[c].dropna()
            if len(v) and (v == v.round()).all() and (v.abs() >= 1000).any():
                df[c] = df[c].astype("Int64")
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False, lineterminator="\n", float_format="%.6g")
    print(f"wrote {path.relative_to(REPO)} ({len(df)} rows)", flush=True)
