"""Where Biomedical Bets code finds its inputs. Import these instead of writing absolute paths.

    from paths import REPO, DATA, PUBLIC, ATLAS

Defaults live inside the repository (data/ is gitignored); override with environment variables to point elsewhere.

    REPO    the repository root
    DATA    downloads and intermediates; DATA/<slug>/ per bet, DATA/logs/ for SLURM logs        (BB_DATA)
    PUBLIC  shared public datasets fetched by each bet's fetch_data.sh:
              PUBLIC/data/  processed public resources (DepMap, HPA, ClinVar, ClinGen, gnomAD, UniProt, ...)
              PUBLIC/raw/   raw public files (GENCODE GTF, ClinVar variant summary, GTEx medians, ...)
              PUBLIC/hg38/  hg38 reference genome                                                (BB_PUBLIC)
    ATLAS   an optional folder for a large shared single-cell atlas                              (BB_ATLAS)
"""
import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DATA = Path(os.environ.get("BB_DATA", REPO / "data"))
PUBLIC = Path(os.environ.get("BB_PUBLIC", DATA / "public"))
ATLAS = Path(os.environ.get("BB_ATLAS", DATA / "atlas"))
