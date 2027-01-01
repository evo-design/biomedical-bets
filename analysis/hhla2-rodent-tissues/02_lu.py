"""HHLA2 and TMIGD2 in an independent naked mole-rat and guinea-pig tissue set (Lu et al. 2022, GEO GSE190756), and
human HHLA2 by tissue (Human Protein Atlas v26 consensus).

Reads the 48 per-sample salmon tables in DATA/lu/ (headerless: transcript name, value; the gene symbol is the text after
the last "=="). Each gene is expressed per million of the table's column total. Writes results/lu_samples.tsv (one row
per sample) and results/lu_medians.tsv (median, minimum, and maximum per species and tissue). From
DATA/hpa/rna_tissue_consensus.tsv.zip, writes results/hpa_hhla2.tsv (human HHLA2 nTPM per tissue).
"""
import re

import pandas as pd

from common import DATA, HERE, RES

RES.mkdir(exist_ok=True)
files = [l.strip() for l in open(HERE / "lu_files.txt") if l.strip()]
rows = []
for f in files:
    m = re.match(r"(GSM\d+)_sort\.(.+?)\.ht2\.(GP|NMR)\.exp", f)
    if not m:
        raise SystemExit(f"unexpected file name {f}")
    gsm, label, sp = m.groups()
    t = re.search(r"(Brain|Heart|Kidney|LiverR|Liver|Lung|Skin|SKin)", label, re.I).group(1)
    tissue = {"liverr": "Liver", "skin": "Skin"}.get(t.lower(), t.capitalize())
    animal = label[: label.lower().rfind(t.lower())]
    d = pd.read_csv(DATA / "lu" / f, sep="\t", header=None, names=["name", "value"])
    sym = d.name.astype(str).str.split("==").str[-1].str.upper()
    tot = d.value.sum()
    if tot <= 0:
        raise SystemExit(f"{f}: empty table")
    rec = dict(gsm=gsm, species=sp, animal=animal, tissue=tissue, col_sum=tot)
    for g in ("HHLA2", "TMIGD2", "ALB"):
        sel = sym == g
        if not sel.any():
            print(f"warning: {g} not found in {f}")
        rec[g.lower() + "_permil"] = float(d.value[sel].sum()) / tot * 1e6
    rows.append(rec)
R = pd.DataFrame(rows)
R.to_csv(RES / "lu_samples.tsv", sep="\t", index=False, float_format="%.4f")
agg = R.groupby(["species", "tissue"]).agg(n=("hhla2_permil", "size"), hhla2_median=("hhla2_permil", "median"),
                                           hhla2_min=("hhla2_permil", "min"), hhla2_max=("hhla2_permil", "max"),
                                           tmigd2_median=("tmigd2_permil", "median")).reset_index()
agg.to_csv(RES / "lu_medians.tsv", sep="\t", index=False, float_format="%.4f")
print(agg.round(3).to_string())

H = pd.read_csv(DATA / "hpa" / "rna_tissue_consensus.tsv.zip", sep="\t")
h = H[H["Gene name"] == "HHLA2"][["Tissue", "nTPM"]].sort_values("nTPM", ascending=False)
if h.empty:
    raise SystemExit("HHLA2 missing from the HPA consensus table")
h.to_csv(RES / "hpa_hhla2.tsv", sep="\t", index=False)
print(h.head(8).to_string())
