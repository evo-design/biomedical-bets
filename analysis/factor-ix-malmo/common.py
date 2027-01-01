"""Shared paths, constants and helpers for analysis/factor-ix-malmo."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "factor-ix-malmo"
DL = DATA / SLUG / "dl"          # downloads (fetch_data.sh)
TAB = DATA / SLUG / "tables"     # extracts of the large inputs (step 1, SLURM)
RES = HERE / "results"           # small result tables
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

# The two F9 variants (GRCh38). rs6048 is the Malmo polymorphism, F9 p.Thr194Ala in the precursor (Thr148Ala in the
# mature protein); its G allele encodes alanine. rs12008759 tags the second F9 cis signal in UK Biobank Olink data.
RS6048 = dict(rsid="rs6048", pos=139551121, ref="A", alt="G", vid="X_139551121_A_G")
RS2 = dict(rsid="rs12008759", pos=139566367, ref="G", alt="A", vid="X_139566367_G_A")
UKBPPP_F9 = "UKB_PPP_EUR_F9_P00740_OID20349_v1"
OLINK_F9 = "OID20349"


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
