#!/usr/bin/env python3
"""Extract the values used on the page from the downloaded inputs (small files; runs in seconds).
  (1) FinnGen R12, seven endpoints: association of rs6608476-G (chrX:116,050,678 A>G) and case/control counts.
  (2) Regional tracks in the colocalization window: FinnGen inguinal hernia and prolonged pregnancy, and the GTEx v8
      uterus AGTR2 eQTL (eQTL Catalogue); hernia and prolonged-pregnancy z-scores for the same alleles.
  (3) The eQTL effect of rs6608476-G on AGTR2 in uterus and adrenal gland.
  (4) Sex-specific inguinal hernia results at rs140000208 (= rs6608476) from Choquet et al. 2022, Data S7.
Outputs: results/finngen_lead.tsv, results/region_finngen.tsv, results/region_eqtl.tsv, results/hernia_vs_prolonged.tsv,
results/eqtl_lead.tsv, results/choquet_sex.tsv."""
import io
import zipfile

import numpy as np
import pandas as pd
from scipy import stats

from common import (AGTR2, DL, EQ_COLS, EQ_STUDIES, FINNGEN, LEAD_ALT, LEAD_POS, LEAD_REF, LEAD_RS, RES, WIN)

RES.mkdir(exist_ok=True)


def finngen(ph):
    d = pd.read_csv(DL / "finngen" / f"{ph}.region.tsv", sep="\t").rename(columns={"#chrom": "chrom"})
    if d.empty:
        raise ValueError(f"empty FinnGen region file for {ph}")
    return d


# ---- (1) lead variant in FinnGen
man = pd.read_csv(DL / "finngen" / "finngen_R12_manifest.tsv", sep="\t").set_index("phenocode")
rows = []
for ph, lab in FINNGEN.items():
    d = finngen(ph)
    r = d[(d.pos == LEAD_POS) & (d.ref == LEAD_REF) & (d.alt == LEAD_ALT)]
    if len(r) != 1:
        raise ValueError(f"{ph}: expected one row for {LEAD_RS}, found {len(r)}")
    r = r.iloc[0]
    rows.append({"endpoint": ph, "label": lab, "n_cases": int(man.loc[ph, "num_cases"]),
                 "n_controls": int(man.loc[ph, "num_controls"]), "beta": r.beta, "se": r.sebeta, "p": r.pval,
                 "af_alt": r.af_alt, "or": np.exp(r.beta), "or_lo": np.exp(r.beta - 1.96 * r.sebeta),
                 "or_hi": np.exp(r.beta + 1.96 * r.sebeta)})
lead = pd.DataFrame(rows)
lead.to_csv(RES / "finngen_lead.tsv", sep="\t", index=False, float_format="%.6g")

# ---- (2) regional tracks
reg = []
for ph in ["K11_HERING", "O15_PREG_PROLONGED"]:
    d = finngen(ph)
    d = d[(d.pos >= WIN[0]) & (d.pos <= WIN[1])]
    reg.append(pd.DataFrame({"endpoint": ph, "pos": d.pos, "ref": d.ref, "alt": d.alt, "beta": d.beta,
                             "se": d.sebeta, "p": d.pval}))
reg = pd.concat(reg).sort_values(["endpoint", "pos", "ref", "alt"])
reg.to_csv(RES / "region_finngen.tsv", sep="\t", index=False, float_format="%.6g")
h = reg[reg.endpoint == "K11_HERING"]
pp = reg[reg.endpoint == "O15_PREG_PROLONGED"]
m = h.merge(pp, on=["pos", "ref", "alt"], suffixes=("_hernia", "_prolonged"))
m["z_hernia"] = m.beta_hernia / m.se_hernia
m["z_prolonged"] = m.beta_prolonged / m.se_prolonged
m[["pos", "ref", "alt", "z_hernia", "z_prolonged", "p_hernia", "p_prolonged"]].to_csv(
    RES / "hernia_vs_prolonged.tsv", sep="\t", index=False, float_format="%.6g")

eq = {t: pd.read_csv(DL / "gtex" / f"eqcat_{q}_region.tsv", sep="\t", header=None, names=EQ_COLS)
      for t, q in EQ_STUDIES.items()}
for t, d in eq.items():
    if d.empty:
        raise ValueError(f"empty eQTL Catalogue region file for {t}")
u = eq["uterus"][eq["uterus"].gene_id == AGTR2]
u = u[(u.position >= WIN[0]) & (u.position <= WIN[1])].drop_duplicates(["position", "ref", "alt"])
u[["position", "ref", "alt", "beta", "se", "pvalue", "rsid"]].sort_values(["position", "ref", "alt"]).to_csv(
    RES / "region_eqtl.tsv", sep="\t", index=False, float_format="%.6g")

# ---- (3) eQTL effect at the lead variant
er = []
for t, d in eq.items():
    r = d[(d.gene_id == AGTR2) & (d.position == LEAD_POS) & (d.ref == LEAD_REF) & (d.alt == LEAD_ALT)]
    if len(r) != 1:
        raise ValueError(f"{t}: expected one AGTR2 row for {LEAD_RS}, found {len(r)}")
    r = r.iloc[0]
    er.append({"tissue": t, "beta": r.beta, "se": r.se, "p": r.pvalue, "maf": r.maf, "median_tpm": r.median_tpm,
               "n_alleles": int(r.an)})
pd.DataFrame(er).to_csv(RES / "eqtl_lead.tsv", sep="\t", index=False, float_format="%.6g")

# ---- (4) Choquet et al. 2022 Data S7 (sex-specific GERA + UKB meta-analyses)
z = zipfile.ZipFile(DL / "choquet2022" / "PMC9262393_supp.zip")
x = pd.read_excel(io.BytesIO(z.read("supplementary_data_hmg-2021-am-00669_choquet_ddac003.xlsx")),
                  sheet_name="Data S7", header=None)
hdr = x.iloc[2].tolist()
if hdr[2] != "SNP" or hdr[11] != "BETA" or hdr[19] != "BETA":
    raise ValueError(f"unexpected Data S7 layout: {hdr}")
r = x[x[2] == "rs140000208"]
if len(r) != 1:
    raise ValueError("rs140000208 not found once in Data S7")
r = r.iloc[0]
if (r[3], r[4]) != ("G", "A"):
    raise ValueError(f"unexpected alleles {r[3]}/{r[4]}")
sx = []
for sex, ib, ise in [("women", 11, 12), ("men", 19, 20)]:
    b, se = float(r[ib]), float(r[ise])
    sx.append({"sex": sex, "effect_allele": "G", "beta": b, "se": se, "or": np.exp(b), "or_lo": np.exp(b - 1.96 * se),
               "or_hi": np.exp(b + 1.96 * se), "p": 2 * stats.norm.sf(abs(b / se))})
sx = pd.DataFrame(sx)
zd = (sx.beta[1] - sx.beta[0]) / np.sqrt(sx.se[0] ** 2 + sx.se[1] ** 2)
sx["z_difference"] = zd
sx["p_difference_two_sided"] = 2 * stats.norm.sf(abs(zd))
sx["z_difference_reported"] = float(r[21])
sx.to_csv(RES / "choquet_sex.tsv", sep="\t", index=False, float_format="%.6g")

print(lead[["endpoint", "n_cases", "n_controls", "beta", "se", "p"]].to_string())
print(pd.DataFrame(er).to_string())
print(sx.to_string())
print("hernia/prolonged shared variants:", len(m), "uterus AGTR2 eQTL variants:", len(u))
