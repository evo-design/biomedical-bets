"""Shared paths and helpers for analysis/stk10-lymphocytes."""
import json
import re
import sys
from pathlib import Path

import numpy as np
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402,F401

DL = DATA / "stk10-lymphocytes" / "dl"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

STK10_ENSG = "ENSG00000072786"
STK10_ENST = "ENST00000176763"
STK10_LEN = 968          # residues of the canonical protein (ENSP00000176763, UniProt O94804)


def ivw(beta, se):
    """Fixed-effect inverse-variance-weighted mean: (beta, se, z, one-sided p for beta < 0, two-sided p, n)."""
    beta, se = np.asarray(beta, float), np.asarray(se, float)
    ok = np.isfinite(beta) & np.isfinite(se) & (se > 0)
    if not ok.any():
        raise ValueError("ivw: no usable estimates")
    w = 1 / se[ok] ** 2
    b = float((w * beta[ok]).sum() / w.sum())
    s = float(np.sqrt(1 / w.sum()))
    z = b / s
    return dict(beta=b, se=s, z=z, p_one_sided_neg=float(norm.cdf(z)), p_two_sided=float(2 * norm.sf(abs(z))), n=int(ok.sum()))


def se_from_p(beta, p):
    """Standard error implied by a two-sided P value and its estimate (used where a source gives no SE)."""
    z = norm.isf(np.clip(np.asarray(p, float), 1e-300, 1) / 2)
    return np.abs(np.asarray(beta, float) / z)


def canonical_tc(rec, gene_id=STK10_ENSG):
    """The canonical-transcript consequence of one VEP record for a gene, or None."""
    tc = [t for t in rec.get("transcript_consequences", []) if t.get("gene_id") == gene_id and t.get("canonical") == 1]
    return tc[0] if tc else None


def vep_table(records, gene_id):
    """VEP records -> list of dicts keyed by (pos, ref, alt) with canonical consequence and LOFTEE call."""
    out = {}
    for rec in records:
        f = rec["input"].split()
        t = canonical_tc(rec, gene_id)
        out[(int(f[1]), f[3], f[4])] = dict(
            consequence=",".join(t["consequence_terms"]) if t else "not_in_canonical",
            lof=t.get("lof") if t else None,
            protein_start=t.get("protein_start") if t else None,
            amino_acids=t.get("amino_acids") if t else None,
        )
    return out


def codon_from_hgvs(hgvsp, hgvsc):
    """Protein position of a variant: from p. notation when present, else the c. position divided by 3."""
    if isinstance(hgvsp, str):
        m = re.search(r"p\.[A-Za-z]{3}(\d+)", hgvsp)
        if m:
            return int(m.group(1))
    m = re.search(r"c\.(\d+)", str(hgvsc))
    if not m:
        raise ValueError(f"no position in {hgvsp} / {hgvsc}")
    return int(np.ceil(int(m.group(1)) / 3))


def dump(obj, name):
    with open(RES / name, "w") as f:
        json.dump(obj, f, indent=1, sort_keys=True)
