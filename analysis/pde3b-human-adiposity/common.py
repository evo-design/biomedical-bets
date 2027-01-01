"""Shared paths and helpers for analysis/pde3b-human-adiposity."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "pde3b-human-adiposity"
DL = DATA / SLUG / "dl"
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
GENE_ID = "ENSG00000152270"
STOP = "11-14843853-C-T"          # PDE3B p.Arg783Ter (rs150090666), GRCh38
# Backman et al. 2021 UK Biobank exome gene-burden summary statistics (GWAS Catalog accessions; rank-inverse-normal
# transformed traits, so effects are in standard deviations)
BACKMAN = {"height": ("GCST90083263", "Standing height (field 50)"),
           "weight": ("GCST90082671", "Weight (field 21002)"),
           "FFM": ("GCST90082891", "Whole body fat-free mass (field 23101)"),
           "BMI": ("GCST90082670", "Body mass index (field 21001)"),
           "fat_pct": ("GCST90082889", "Body fat percentage (field 23099)"),
           "IGF1": ("GCST90083018", "IGF-1 (field 30770)"),
           "TG": ("GCST90083030", "Triglycerides (field 30870)"),
           "HDL": ("GCST90083017", "HDL cholesterol (field 30760)")}
FINNGEN = {"BMI": "BMI_IRN", "weight": "WEIGHT_IRN", "height": "HEIGHT_IRN"}


def load(name):
    with open(DL / name) as f:
        return json.load(f)


def write_tsv(df, name):
    RES.mkdir(parents=True, exist_ok=True)
    p = RES / name
    df.to_csv(p, sep="\t", index=False)
    print(f"wrote {p} ({len(df)} rows)", flush=True)
