"""rs758800 in the BloodVariome effect matrix (Table S4D: 1,005 flow-cytometry traits x 259 lead variants, 11,983
Swedes), the BloodVariome antibody panels (Table S1B: is CD80 stained?), eQTLGen whole-blood cis-eQTLs, and plasma
CD80 in the UK Biobank Pharma Proteomics Project.

Outputs (results/):
  bv_rs758800_all.tsv      every BloodVariome trait at rs758800, effects for the C allele
  bv_moved_per_lead.tsv    for each of the 259 lead variants, the number of traits with p < 5e-5
  bv_cd80_antibodies.tsv   Table S1B rows that name CD80 (empty file with header if none)
  eqtlgen_rs758800.tsv     eQTLGen genes at rs758800, z for the C allele
  plasma_cd80.tsv          UKB-PPP plasma CD80 at rs758800, for the C allele
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "cd80-myeloid-3p21" / "dl"
XLSX = DL / "bloodvariome" / "EMS215071-supplement-Supplementary_Tables.xlsx"
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
MOVED_P = 5e-5

# ---- BloodVariome Table S4D ----
raw = pd.read_excel(XLSX, sheet_name="S4D - Effect matrix", header=None)
hdr = [str(x) for x in raw.iloc[4]]
body = raw.iloc[5:].reset_index(drop=True)
body.columns = hdr
body = body[body["cs_id"].astype(str).str.startswith("cs_")].reset_index(drop=True)
bcols = [c for c in hdr[10:] if c.endswith(" (Beta)")]
pcols = [c for c in hdr[10:] if c.endswith(" (P)")]
traits = [c[:-7] for c in bcols]
assert [c[:-4] for c in pcols] == traits
B = body[bcols].apply(pd.to_numeric, errors="coerce").to_numpy(float)
P = body[pcols].apply(pd.to_numeric, errors="coerce").to_numpy(float)
print(f"S4D: {len(traits)} traits x {len(body)} lead variants")
moved = pd.DataFrame({"cs_id": body.cs_id.astype(str), "rsid": body.rsID.astype(str),
                      "n_moved": (P < MOVED_P).sum(1), "n_tested": np.isfinite(P).sum(1)})
moved.sort_values(["cs_id"]).to_csv(OUT / "bv_moved_per_lead.tsv", sep="\t", index=False)
j = np.where(body.rsID.astype(str) == "rs758800")[0]
if len(j) != 1:
    raise RuntimeError(f"rs758800: {len(j)} rows in S4D")
row = body.iloc[j[0]]
if {row.EA, row.OA} != {"C", "T"}:
    raise RuntimeError(f"rs758800 alleles {row.EA}/{row.OA}")
s = 1.0 if row.EA == "C" else -1.0
allt = pd.DataFrame({"trait": traits, "beta_C": s * B[j[0]], "p": P[j[0]]}).dropna().sort_values(["p", "trait"])
allt["eaf_C_pct"] = float(row.EAF) if row.EA == "C" else 100 - float(row.EAF)
allt.to_csv(OUT / "bv_rs758800_all.tsv", sep="\t", index=False, float_format="%.6g")
print(f"rs758800 (S4D effect allele {row.EA}, EAF {row.EAF}%): {(allt.p < MOVED_P).sum()} of {len(allt)} traits "
      f"at p < {MOVED_P}")
print(allt.head(10).to_string())
print("CD80 traits in S4D:", [t for t in traits if "CD80" in t])

s1b = pd.read_excel(XLSX, sheet_name="S1B - Antibody panels", header=None).fillna("").astype(str)
hits = [" | ".join(v for v in r if v) for r in s1b.itertuples(index=False) if any("CD80" in v for v in r)]
pd.DataFrame({"row": hits}).to_csv(OUT / "bv_cd80_antibodies.tsv", sep="\t", index=False)
print(f"S1B rows naming CD80: {len(hits)} (of {len(s1b)} rows)")

# ---- eQTLGen (assessed allele T in the file; report z for C) ----
e = pd.read_csv(DL / "eqtlgen" / "eqtlgen_cis_rows.tsv", sep="\t")
e = e[e.SNP == "rs758800"].copy()
if not set(e.AssessedAllele) <= {"C", "T"} or e.empty:
    raise RuntimeError("unexpected eQTLGen alleles or no rows")
e["z_C"] = np.where(e.AssessedAllele == "C", e.Zscore, -e.Zscore)
e = e[["GeneSymbol", "Gene", "z_C", "Pvalue", "NrSamples"]].sort_values("z_C", key=abs, ascending=False)
e.to_csv(OUT / "eqtlgen_rs758800.tsv", sep="\t", index=False, float_format="%.6g")
print(e.head(8).to_string())

# ---- UKB-PPP plasma CD80 ----
u = pd.read_csv(DL / "ukbppp" / "GCST90468650__rs758800.tsv", sep="\t", dtype={"effect_allele": str,
                                                                              "other_allele": str})
u = u[u.rsid == "rs758800"]
if len(u) != 1:
    raise RuntimeError(f"UKB-PPP: {len(u)} rows for rs758800")
r = u.iloc[0]
sg = 1 if r.effect_allele == "C" else -1
af = r.effect_allele_frequency if sg == 1 else 1 - r.effect_allele_frequency
pl = pd.DataFrame([dict(protein="CD80", allele="C", allele_freq=af, n=int(r.n), beta=sg * r.beta,
                        se=r.standard_error, z=sg * r.beta / r.standard_error, p=r.p_value)])
pl.to_csv(OUT / "plasma_cd80.tsv", sep="\t", index=False, float_format="%.6g")
print(pl.to_string())
