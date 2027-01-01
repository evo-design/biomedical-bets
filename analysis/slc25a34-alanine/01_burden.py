"""Step 01: SLC25A34 gene-burden results for all 249 UK Biobank NMR measures (Zoodsma et al. 2025).

Reads the 249 GWAS Catalog gene-burden files (REGENIE, 434,646 people of British ancestry, no polygenic-score
adjustment), keeps the SLC25A34 rows (every mask and allele-frequency bin, plus the across-mask ACAT p value), and
writes
  results/burden_slc25a34.tsv     one row per measure and mask
  results/burden_by_trait.tsv     per measure: best mask, its z and p, and the z of the masks used on the page
"""
import gzip
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
DL = DATA / "slc25a34-alanine" / "dl"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
KEY = "SLC25A34(ENSG00000162461)"

studies = pd.read_csv(HERE / "burden_studies.tsv", sep="\t")
if len(studies) != 249:
    raise RuntimeError(f"expected 249 burden studies, found {len(studies)}")
rows = []
for acc, trait in zip(studies.accession, studies.trait):
    f = DL / "burden" / f"{acc}.tsv.gz"
    with gzip.open(f, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
    # gzip -dc piped into grep -F is much faster than scanning in Python; gzip -t first so a truncated file fails
    subprocess.run(["gzip", "-t", str(f)], check=True)
    r = subprocess.run(f"gzip -dc '{f}' | grep -F '{KEY}'", shell=True, capture_output=True, text=True)
    if r.returncode not in (0, 1):
        raise RuntimeError(f"reading {f} failed: {r.stderr}")
    hits = [dict(zip(hdr, line.split("\t"))) for line in r.stdout.splitlines()]
    if not hits:
        raise RuntimeError(f"no SLC25A34 rows in {f}")
    for h in hits:
        mask = h["rs_id"][len(KEY) + 1:] if h["rs_id"] != KEY else "ACAT"
        beta = float(h["beta"]) if h["beta"] != "NA" else np.nan
        se = float(h["standard_error"]) if h["standard_error"] != "NA" else np.nan
        rows.append({"accession": acc, "trait": trait, "mask": mask, "beta": beta, "se": se,
                     "mlog10p": float(h["neg_log_10_p_value"]), "n": h["n"], "test": h["test"]})
B = pd.DataFrame(rows)
B["z"] = B.beta / B.se
B = B.sort_values(["accession", "mask"]).reset_index(drop=True)
B.to_csv(RES / "burden_slc25a34.tsv", sep="\t", index=False, float_format="%.6g")

masks = B[B["mask"] != "ACAT"]
best = masks.loc[masks.groupby("accession").mlog10p.idxmax()].set_index("accession")
out = studies[["accession", "trait"]].set_index("accession")
out["best_mask"] = best["mask"]
out["best_z"] = best["z"]
out["best_mlog10p"] = best["mlog10p"]
for m in ["M4b.0.005", "M3a.0.005", "M1.0.005"]:
    s = masks[masks["mask"] == m].set_index("accession")
    out[f"z_{m}"] = s["z"]
    out[f"beta_{m}"] = s["beta"]
    out[f"se_{m}"] = s["se"]
    out[f"mlog10p_{m}"] = s["mlog10p"]
acat = B[B["mask"] == "ACAT"].set_index("accession")
out["acat_mlog10p"] = acat["mlog10p"]
out = out.reset_index().sort_values("best_mlog10p", ascending=False)
out.to_csv(RES / "burden_by_trait.tsv", sep="\t", index=False, float_format="%.6g")
print(f"burden: {B.accession.nunique()} measures, {len(B)} SLC25A34 rows")
print(out.head(8)[["trait", "best_mask", "best_z", "best_mlog10p"]].to_string(index=False))
