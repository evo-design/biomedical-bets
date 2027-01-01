"""Shared paths and readers for the paqr7-gly272arg analysis."""
import io
import json
import sys
import zipfile
from pathlib import Path

import openpyxl
import pandas as pd
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "paqr7-gly272arg"
D = DATA / SLUG
RES = HERE / "results"
RES.mkdir(exist_ok=True)

LEAD, LEAD_POS, ALT = "rs6689014", 25863026, "T"     # Gly272Arg, GRCh38; T is the Arg (minor) allele
TYR48 = "rs140408744"                                  # Tyr48Cys; C is the Cys allele
TARGET = "PI 18:0/18:2"
REGION = "1_25855000_25880000"
XLSX = D / "supp" / "41588_2024_1965_MOESM4_ESM.xlsx"

# CLSA (Chen et al. 2023) phospholipid species read at the locus, and Knight ADRC (Yang et al. 2025)
CLSA = {
    "GCST90200067": "PI 18:0/18:2", "GCST90200332": "PI 16:0/18:2", "GCST90200077": "PI 18:0/18:1",
    "GCST90200080": "PI 16:0/18:1", "GCST90199649": "PI 18:0/20:4", "GCST90200037": "PC 18:0/18:2",
    "GCST90200028": "PC 18:0/18:1", "GCST90200039": "PE 18:0/18:2", "GCST90199831": "PE 18:0/18:1",
}
KNIGHT = {"GCST90615992": "PI 18:0/18:2"}
GENERISK = {"GCST90277362": "PI 18:0/18:2", "GCST90277359": "PI 16:0/18:2"}
SURENDRAN = "GCST90244971"
METSIM_NAME = "1-stearoyl-2-linoleoyl-GPI (18:0/18:2)"


def write_tsv(df, name):
    df.to_csv(RES / name, sep="\t", index=False, float_format="%.6g")


def sheet(name):
    """One supplementary table as a DataFrame (header = first row with more than four filled cells)."""
    ws = openpyxl.load_workbook(XLSX, read_only=True)[name]
    rows = list(ws.iter_rows(values_only=True))
    hi = next(i for i, r in enumerate(rows[:6]) if sum(1 for v in r if v is not None) > 4)
    hdr = [" ".join(str(h).split()) if h is not None else f"c{j}" for j, h in enumerate(rows[hi])]
    return pd.DataFrame([r for r in rows[hi + 1:] if r and any(v is not None for v in r)], columns=hdr)


def paqr7_rows(name):
    s = sheet(name)
    r = s[(s.Gene == "PAQR7") & (s.Biochemical == "1-stearoyl-2-linoleoyl-GPI (18:0/18:2)")]
    if r.empty:
        raise RuntimeError(f"no PAQR7 PI 18:0/18:2 rows in {name}")
    return r.reset_index(drop=True)


def read_region(path):
    d = pd.read_csv(path, sep="\t", dtype=str)
    if d.empty:
        raise RuntimeError(f"empty extract {path}")
    pick = lambda *c: next(x for x in c if x in d.columns)  # noqa: E731
    out = pd.DataFrame({
        "rsid": d[pick("hm_rsid", "rsid")],
        "pos": pd.to_numeric(d[pick("hm_pos", "base_pair_location")], errors="coerce"),
        "ea": d[pick("hm_effect_allele", "effect_allele")], "oa": d[pick("hm_other_allele", "other_allele")],
        "beta": pd.to_numeric(d[pick("hm_beta", "beta")], errors="coerce"),
        "se": pd.to_numeric(d["standard_error"], errors="coerce"),
        "eaf": pd.to_numeric(d[pick("hm_effect_allele_frequency", "effect_allele_frequency")], errors="coerce"),
        "n": pd.to_numeric(d["n"], errors="coerce") if "n" in d.columns else float("nan"),
    })
    if "p_value" in d.columns:
        out["p"] = pd.to_numeric(d["p_value"], errors="coerce")
    else:
        out["p"] = 10 ** -pd.to_numeric(d["neg_log_10_p_value"], errors="coerce")
    return out


def at_allele(reg, rsid, allele):
    """dict(beta, se, p, eaf, n) for `allele` of `rsid`; fails if the variant or allele is absent."""
    r = reg[reg.rsid == rsid]
    if len(r) != 1:
        raise RuntimeError(f"{rsid}: {len(r)} rows")
    r = r.iloc[0]
    if allele == r.ea:
        s, f = 1, r.eaf
    elif allele == r.oa:
        s, f = -1, 1 - r.eaf
    else:
        raise RuntimeError(f"allele {allele} not in {rsid} ({r.ea}/{r.oa})")
    return dict(beta=s * r.beta, se=r.se, p=r.p, eaf=f, n=r.n)


def contrast(b1, s1, b2, s2):
    """Difference of two effects with the sum of SEs as a conservative SE (any correlation allowed)."""
    d = b1 - b2
    z = d / (s1 + s2)
    return d, s1 + s2, z, 2 * norm.sf(abs(z))


def metsim():
    return json.load(open(D / "metsim" / "metsim_1_25863026_C_T.json"))


def gc_rows(token):
    """Rows of the GWAS Catalog association table (December 8, 2026 release) whose line contains `token`."""
    z = zipfile.ZipFile(D / "gwas_catalog" / "gwas-catalog-associations_ontology-annotated-full.zip")
    name = [n for n in z.namelist() if n.endswith(".tsv")][0]
    keep, head = [], None
    with z.open(name) as fh:
        for raw in io.TextIOWrapper(fh, encoding="utf-8", errors="replace"):
            if head is None:
                head = raw
            elif token in raw:
                keep.append(raw)
    if not keep:
        raise RuntimeError(f"no GWAS Catalog rows contain {token}")
    return pd.read_csv(io.StringIO(head + "".join(keep)), sep="\t", dtype=str)
