"""CMTM6 Thr91Ala and reference variants in the BloodVariome effect matrix (Table S4D: 1,005 flow-cytometry traits x
259 lead variants, 11,983 Swedes), plus the antibody clone for CD27 (Table S1B) and the trans-pQTL row (Table S10).

Outputs (results/):
  bv_rs35574803_all.tsv     every trait at rs35574803 (effect allele C, Ala91): beta, p
  bv_moved_per_lead.tsv     for each of the 259 lead variants, the number of traits with p < 5e-5
  bv_reference_cd27.tsv     CD27 on memory-B gates for the reference variants (CD40, CD27, FCGR2A)
  bv_tables.tsv             the S1B CD27 antibody row(s), the S10 and S6B rows for rs35574803 (S6B lists the overlap
                            with the Orru et al. 2020 GWAS Catalog rows), and the S1C gate definitions
                            of exhausted, pre-switch memory, and switched memory B cells
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

XLSX = DATA / "cmtm6-cd27" / "dl" / "bloodvariome" / "EMS215071-supplement-Supplementary_Tables.xlsx"
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)

raw = pd.read_excel(XLSX, sheet_name="S4D - Effect matrix", header=None)
hdr = [str(x) for x in raw.iloc[4]]
body = raw.iloc[5:].reset_index(drop=True)
body.columns = hdr
body = body[body["cs_id"].astype(str).str.startswith("cs_")].reset_index(drop=True)
bcols = [c for c in hdr[10:] if c.endswith(" (Beta)")]
pcols = [c for c in hdr[10:] if c.endswith(" (P)")]
traits = [c[:-7] for c in bcols]
assert [c[:-4] for c in pcols] == traits
MOVED_P = 0.05 / len(traits)   # Bonferroni across the S4D traits for a single variant (0.05/1,005 = 4.98e-5)
B = body[bcols].apply(pd.to_numeric, errors="coerce").to_numpy(float)
P = body[pcols].apply(pd.to_numeric, errors="coerce").to_numpy(float)
print(f"S4D: {len(traits)} traits x {len(body)} lead variants")

moved = pd.DataFrame({"cs_id": body.cs_id.astype(str), "rsid": body.rsID.astype(str),
                      "n_moved": (P < MOVED_P).sum(1), "n_tested": np.isfinite(P).sum(1)})
moved.sort_values(["cs_id"]).to_csv(OUT / "bv_moved_per_lead.tsv", sep="\t", index=False)

i = int(np.where(body.rsID.astype(str) == "rs35574803")[0][0])
row = body.iloc[i]
assert (row.OA, row.EA) == ("T", "C"), (row.OA, row.EA)
allt = pd.DataFrame({"trait": traits, "beta": B[i], "p": P[i]}).dropna().sort_values(["p", "trait"])
allt.to_csv(OUT / "bv_rs35574803_all.tsv", sep="\t", index=False, float_format="%.6g")
print(f"rs35574803 (EA C, EAF {row.EAF}%): {(allt.p < MOVED_P).sum()} of {len(allt)} traits at p < {MOVED_P}")
print(allt.head(8).to_string())

ref = []
for rs in ["rs35574803", "rs4810485", "rs25680", "rs1801274"]:
    j = np.where(body.rsID.astype(str) == rs)[0]
    if len(j) != 1:
        raise RuntimeError(f"{rs}: {len(j)} rows in S4D")
    r = body.iloc[j[0]]
    for t in ["CD27 in pre-switch memory B", "CD27 in switched memory B"]:
        k = traits.index(t)
        ref.append(dict(rsid=rs, ea=r.EA, oa=r.OA, eaf_pct=r.EAF, trait=t, beta=B[j[0], k], p=P[j[0], k]))
pd.DataFrame(ref).to_csv(OUT / "bv_reference_cd27.tsv", sep="\t", index=False, float_format="%.6g")

s1b = pd.read_excel(XLSX, sheet_name="S1B - Antibody panels", header=None).fillna("").astype(str)
s10 = pd.read_excel(XLSX, sheet_name="S10 - Surface pQTLs", header=None).fillna("").astype(str)
s1c = pd.read_excel(XLSX, sheet_name="S1C - Cell populations", header=None).fillna("").astype(str)
s6b = pd.read_excel(XLSX, sheet_name="S6B - Overlap previous studies", header=None).fillna("").astype(str)
keep = [("S1B", " | ".join(v for v in r if v)) for r in s1b.itertuples(index=False)
        if any("CD27" == v.strip() or v.strip().startswith("CD27 ") for v in r)]
keep += [("S10", " | ".join(v for v in r if v)) for r in s10.itertuples(index=False)
         if "rs35574803" in list(r)]
keep += [("S6B", " | ".join(v for v in r if v)) for r in s6b.itertuples(index=False)
         if "rs35574803" in list(r)]
keep += [("S1C", " | ".join(v for v in r if v)) for r in s1c.itertuples(index=False)
         if r[0].strip() in ("Exhausted B cells", "Pre-switched memory B cells", "Switched memory B cells")]
pd.DataFrame(keep, columns=["table", "row"]).to_csv(OUT / "bv_tables.tsv", sep="\t", index=False)
for k in keep:
    print(k)
