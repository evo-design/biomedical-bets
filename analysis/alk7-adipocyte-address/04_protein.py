"""Step 4: what the Human Protein Atlas v26 protein data say about ALK7 (ACVR1C).

- Immunohistochemistry (normal_ihc_data): staining level per tissue cell type and the antibody reliability score.
- Mass-spectrometry tissue proteome (ms_tissue; 20 tissues, adipose tissue not among them) and Deep Visual Proteomics
  of 27 cell types (dvp_cell_type): in how many tissues or cell types a protein has a quantified intensity. The
  activin/TGF-beta/BMP type I receptors (ALK1-7) are shown together, with abundant surface and adipocyte proteins as
  references, to judge how sensitive these panels are for this receptor class.

Outputs: results/hpa_ihc_acvr1c.tsv, results/hpa_ms_detection.tsv, results/hpa_dvp_detection.tsv.
"""
import zipfile

import pandas as pd

from common import DL, RES, write_tsv

TYPE_I = [("ACVRL1", "ALK1"), ("ACVR1", "ALK2"), ("BMPR1A", "ALK3"), ("ACVR1B", "ALK4"), ("TGFBR1", "ALK5"),
          ("BMPR1B", "ALK6"), ("ACVR1C", "ALK7")]
REFS = [("INSR", "insulin receptor"), ("TFRC", "transferrin receptor"), ("ASGR1", "asialoglycoprotein receptor 1"),
        ("PLIN1", "perilipin 1"), ("ADIPOQ", "adiponectin"), ("CD36", "CD36"), ("AQP7", "aquaporin 7")]
GENES = [g for g, _ in TYPE_I + REFS]


def read_zip(name, genes):
    with zipfile.ZipFile(DL / "hpa" / name) as zf:
        (inner,) = [n for n in zf.namelist() if n.endswith(".tsv")]
        with zf.open(inner) as fh:
            t = pd.read_csv(fh, sep="\t", dtype=str)
    return t[t["Gene name"].isin(genes)].copy()


# immunohistochemistry
ihc = read_zip("normal_ihc_data.tsv.zip", ["ACVR1C"])
ihc["adipocyte"] = ihc["Cell type"].str.lower().eq("adipocytes")
write_tsv(ihc.sort_values(["Tissue", "Cell type"]), RES / "hpa_ihc_acvr1c.tsv")
print("IHC reliability:", ihc.Reliability.unique().tolist())
print(ihc[ihc.adipocyte][["Tissue", "Cell type", "Level"]].to_string())
print("non-adipocyte rows by level:", ihc[~ihc.adipocyte].Level.value_counts().to_dict())

# mass-spectrometry tissue proteome and Deep Visual Proteomics
label = dict(TYPE_I + REFS)
for fname, col, out in [("ms_tissue.tsv.zip", "Tissue", "hpa_ms_detection.tsv"),
                        ("dvp_cell_type.tsv.zip", "Cell type", "hpa_dvp_detection.tsv")]:
    t = read_zip(fname, GENES)
    t["detected"] = pd.to_numeric(t["Intensity"], errors="coerce").notna()
    rows = []
    for g in GENES:
        s = t[t["Gene name"] == g]
        if s.empty:
            raise SystemExit(f"{g} has no rows in {fname}")
        rows.append((g, label[g], "type I receptor" if g in dict(TYPE_I) else "reference", int(s.detected.sum()),
                     len(s), ";".join(sorted(s.loc[s.detected, col]))))
    d = pd.DataFrame(rows, columns=["gene", "protein", "group", "n_detected", "n_total", "detected_in"])
    write_tsv(d, RES / out)
    print(fname, "panel size", t[col].nunique(), "adipose in panel:", any("adipo" in x.lower() for x in t[col].unique()))
    print(d.to_string())
