"""Define the set of Orru et al. 2020 traits read at rs758800 from the study's own trait tables.

Source: the Supplementary Tables of Orru et al. 2020 (Nature Genetics; file 41588_2020_684_MOESM3_ESM.xlsx, downloaded
once into $BB_DATA/cd80-myeloid-3p21/dl/orru_supp/):
  Table 1A  antibodies, fluorochromes, and clones of each flow-cytometry panel
  Table 1B  the 731 traits: trait type, panel, statistical trait name, trait, GWAS Catalog accession
  Table 2A  the same traits with the study's lineage class (L lymphoid, M myeloid, BOTH, or NA)

Rule: every trait of type MFI (median fluorescence intensity, the surface level of one marker on one gated population)
that the study classes as myeloid (M) or as both lymphoid and myeloid (BOTH, the traits on all dendritic cells), plus
every MFI trait on plasmacytoid dendritic cells, which the study classes as lymphoid but measures in its dendritic-cell
panel. Morphological parameters (forward and side scatter) are not surface levels and are left out, as are gates the
study does not class as myeloid (CD14- CD16- cells of the monocyte panel, class NA; CD33- cells of the myeloid-cell
panel, class L).

Outputs:
  results/orru_traits.tsv      one row per trait in the set: acc, trait, panel, lineage, marker, population, cells
                               (cells: mono, mdc, pdc, dc, gran, or other)
  results/orru_antibodies.tsv  Table 1A: panel, antibody, fluorochrome, clone
"""
import re
import sys
from pathlib import Path

import openpyxl
import pandas as pd
import requests

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

URL = ("https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-020-0684-4/MediaObjects/"
       "41588_2020_684_MOESM3_ESM.xlsx")
XLSX = DATA / "cd80-myeloid-3p21" / "dl" / "orru_supp" / "41588_2020_684_MOESM3_ESM.xlsx"
OUT = HERE / "results"
UA = {"User-Agent": "generic-research-client/1.0"}


def clean(x):
    return re.sub(r"\s+", " ", str(x)).strip() if x is not None else None


def sheet(wb, name, header_row):
    rows = list(wb[name].iter_rows(values_only=True))
    hdr = [clean(h) for h in rows[header_row]]
    return hdr, rows[header_row + 1:]


if not (XLSX.exists() and XLSX.stat().st_size > 0):
    XLSX.parent.mkdir(parents=True, exist_ok=True)
    r = requests.get(URL, headers=UA, timeout=600)
    r.raise_for_status()
    XLSX.with_suffix(".part").write_bytes(r.content)
    XLSX.with_suffix(".part").rename(XLSX)
    print("downloaded", URL)
wb = openpyxl.load_workbook(XLSX, read_only=True, data_only=True)

# Table 1B: trait type, panel, statistical name, trait, accession
hdr, rows = sheet(wb, "Supplementary Table 1B", 3)
assert hdr[:5] == ["Trait type", "Panel", "Statistical trait name", "Trait", "GWAS Catalog Accession Number"], hdr
b = pd.DataFrame([[clean(x) for x in r[:5]] for r in rows if r[0]],
                 columns=["trait_type", "panel", "stat_name", "trait", "acc"])
# Table 2A: lineage class (column "Lymphoid/Myeloid")
hdr, rows = sheet(wb, "Supplementary Table 2A", 5)
i_name, i_lin = hdr.index("Statistical trait name"), hdr.index("Lymphoid/Myeloid")
a = pd.DataFrame([[clean(r[i_name]), clean(r[i_lin])] for r in rows if r[0]], columns=["stat_name", "lineage"])
if len(b) != 731 or b.acc.nunique() != 731 or b.stat_name.nunique() != 731:
    raise RuntimeError(f"Table 1B: expected 731 unique traits, found {len(b)}")
if set(a.stat_name) != set(b.stat_name) or len(a) != len(b):
    raise RuntimeError("Tables 1B and 2A list different traits")
t = b.merge(a, on="stat_name", validate="one_to_one")

mfi = t[t.trait_type == "MFI"].copy()
mfi["marker"] = mfi.trait.str.split(" on ", n=1).str[0].str.strip()
mfi["population"] = mfi.trait.str.split(" on ", n=1).str[1].str.strip()
if mfi.population.isna().any():
    raise RuntimeError(f"MFI traits without ' on ': {mfi[mfi.population.isna()].trait.tolist()}")
pdc = mfi.population.str.contains("plasmacytoid DC", regex=False)
if not (mfi[pdc].lineage == "L").all():
    raise RuntimeError("expected every plasmacytoid-DC trait to be classed lymphoid")
sel = mfi[mfi.lineage.isin(["M", "BOTH"]) | pdc].copy()


def cells(pop):
    if "plasmacytoid DC" in pop:
        return "pdc"
    if "myeloid DC" in pop:
        return "mdc"
    if pop in ("DC", "CD62L+ DC"):
        return "dc"
    if "monocyte" in pop and "MDSC" not in pop:
        return "mono"
    if pop == "granulocyte":
        return "gran"
    return "other"


sel["cells"] = sel.population.map(cells)
sel = sel.sort_values("acc")[["acc", "trait", "panel", "lineage", "marker", "population", "cells"]]
OUT.mkdir(exist_ok=True)
sel.to_csv(OUT / "orru_traits.tsv", sep="\t", index=False)
print(f"{len(t)} traits; {len(mfi)} MFI; set {len(sel)} "
      f"(M {int((sel.lineage == 'M').sum())}, BOTH {int((sel.lineage == 'BOTH').sum())}, "
      f"plasmacytoid DC {int(pdc.sum())})")
print(sel.groupby("cells").size().to_string())

# Table 1A: antibodies by panel (the panel name is given on the first row of each panel only)
hdr, rows = sheet(wb, "Supplementary Table 1A", 4)
assert hdr[:4] == ["Panel", "Antibody anti-", "Fluorochrome", "Clone"], hdr
ab, panel = [], None
for r in rows:
    if r[1] is None:
        continue
    panel = clean(r[0]) or panel
    ab.append(dict(panel=panel, antibody=clean(r[1]), fluorochrome=clean(r[2]), clone=clean(r[3])))
pd.DataFrame(ab).to_csv(OUT / "orru_antibodies.tsv", sep="\t", index=False)
print(f"{len(ab)} antibody rows")
