"""Same-laboratory heart proteomes of four species (Linscheid et al. 2021, PLoS Biology; S1-S4 Tables, MaxQuant iBAQ).

PMCA4 share = iBAQ(ATP2B4) / (iBAQ(ATP2B4) + iBAQ(ATP2B1)) per sample (chamber of one heart). Control: the MYH7 share
of MYH6 + MYH7 (beta myosin is the main ventricular isoform in large mammals, alpha myosin in rodents).
Protein groups with the same gene name are summed (pig ATP2B4 is split over two Ensembl genes).
Writes results/linscheid_samples.tsv and results/linscheid_summary.tsv.
"""
import re

import pandas as pd

from common import D, RES, share

FILES = {"human": "s002", "mouse": "s003", "rat": "s004", "pig": "s005"}
rows, peps = [], []
for sp, s in FILES.items():
    x = pd.ExcelFile(D / "linscheid2021" / f"pbio.3001144.{s}.xlsx")
    sheet = [n for n in x.sheet_names if n.lower().startswith("all proteins")][0]
    raw = x.parse(sheet, header=None, nrows=10)
    hdr = [i for i in range(len(raw)) if raw.iloc[i].astype(str).str.fullmatch("(?i)gene name").any()][0]
    d = x.parse(sheet, header=hdr)
    gcol = [c for c in d.columns if str(c).lower() == "gene name"][0]
    d["G"] = d[gcol].astype(str).str.upper()
    ib = [c for c in d.columns if re.fullmatch(r"iBAQ .+", str(c))]
    if not ib:
        raise SystemExit(f"{sp}: no iBAQ columns")

    def val(g, required=True):
        # pig has two protein groups annotated ATP2B4 (two Ensembl genes); they are summed
        r = d[d.G == g]
        if len(r) == 0:
            if required:
                raise SystemExit(f"{sp}: no row for {g}")
            print(f"WARNING {sp}: no protein group named {g}; control not computed")
            return pd.Series(float("nan"), index=ib + ["Peptides", "Unique peptides"])
        if len(r) > 1:
            print(f"{sp}: {len(r)} protein groups for {g}, summed")
        return r[ib + ["Peptides", "Unique peptides"]].astype(float).sum()

    a1, a4, m6, m7 = val("ATP2B1"), val("ATP2B4"), val("MYH6", False), val("MYH7", False)
    for g, r in (("ATP2B1", a1), ("ATP2B4", a4)):
        peps.append(dict(species=sp, gene=g, peptides=int(r["Peptides"]), unique_peptides=int(r["Unique peptides"])))
    for c in ib:
        samp = c[5:]
        chamber = re.search(r"(LA|LV|RA|RV)$", samp).group(1)
        rows.append(dict(species=sp, sample=samp, chamber=chamber, ATP2B1=float(a1[c]), ATP2B4=float(a4[c]),
                         share=share(a4[c], a1[c]), myh7_share=share(m7[c], m6[c])))
R = pd.DataFrame(rows).sort_values(["species", "sample"])
R.to_csv(RES / "linscheid_samples.tsv", sep="\t", index=False, float_format="%.6g")
S = (R.dropna(subset=["share"]).groupby(["species", "chamber"])
     .agg(n=("share", "size"), median=("share", "median"), min=("share", "min"), max=("share", "max"),
          myh7_median=("myh7_share", "median")).reset_index())
S.to_csv(RES / "linscheid_summary.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(peps).to_csv(RES / "linscheid_peptides.tsv", sep="\t", index=False)
print(S.round(3).to_string(index=False))
print(pd.DataFrame(peps).to_string(index=False))
