"""Shared settings for analysis/clinvar-vus-partners."""
import re
import sys
from pathlib import Path

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "clinvar-vus-partners"
RAW = D / "raw"
PQ = D / "parquet"
RES = A / "results"

# Monthly ClinVar releases from the NCBI archive (first release of each month).
SNAPSHOTS = ["2020-12", "2022-12", "2025-01", "2026-12"]
# Paired cohorts: (baseline, middle, end).
COHORTS = [("2020-12", "2022-12", "2025-01"), ("2022-12", "2025-01", "2026-12")]
# Broader test: (start, end).
BROAD = [("2022-12", "2025-01"), ("2025-01", "2026-12")]

# One corporate submitter group (two laboratory names under common ownership) accounts for most moves.
GROUP_RX = re.compile(r"labcorp|laboratory corporation|invitae", re.I)

P_TERMS = {"pathogenic", "likely pathogenic", "pathogenic/likely pathogenic", "pathogenic, low penetrance",
           "likely pathogenic, low penetrance", "pathogenic/likely pathogenic, low penetrance"}
B_TERMS = {"benign", "likely benign", "benign/likely benign"}
NO_CRITERIA = {"no assertion criteria provided", "no assertion provided", "no classification provided",
               "no classifications from unflagged records", "flagged submission", "-"}


def family(s):
    """Map a submission's classification to P (pathogenic family), B (benign family), V (uncertain) or O (other)."""
    s = str(s).strip().lower()
    if s in P_TERMS:
        return "P"
    if s in B_TERMS:
        return "B"
    if s == "uncertain significance":
        return "V"
    return "O"
