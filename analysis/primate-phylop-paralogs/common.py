"""Shared paths and helpers for the primate-phylop-paralogs analysis."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import REPO, DATA, PUBLIC  # noqa: E402

SLUG = "primate-phylop-paralogs"
OWN = DATA / SLUG            # downloads and large intermediates
RES = HERE / "results"       # small result tables kept in the repository
FIGS = HERE / "figures"
BW = OWN / "bw"
REF = OWN / "ref"
HG38 = PUBLIC / "hg38" / "hg38.fa"

# phyloP tracks scored at every exon (short name -> bigWig file)
TRACKS = {
    "prim2023": BW / "hg38.phyloP447wayPrimates.bw",       # UCSC 447-way primate phyloP subtrack (2023-08-30)
    "mam2023": BW / "hg38.phyloP447way.bw",                # UCSC 447-way mammal-wide phyloP (2023)
    "primLRT2023": BW / "hg38.phyloP447wayLRT.bw",         # UCSC "447 phyloP primates LRT" subtrack (2023-10-04)
    "prim2026": BW / "447-mammalian-2022v1.fix2.single.phyloP.rPrimatesAnc000.bw",  # authors' corrected primate phyloP
    "p30": BW / "hg38.phyloP30way.bw",                     # UCSC multiz 30-way phyloP
}
REGIME_MAM, REGIME_PRIM = 4.0, 0.15   # regime: mammal-wide pos12 mean >= 4 and primate pos12 mean <= 0.15
SEED = 34
