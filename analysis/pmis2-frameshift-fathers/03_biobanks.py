"""Step 3: number of children fathered (Pan-UK Biobank field 2405) and infertility (FinnGen R12) by c.69del dosage.

If men homozygous for the deletion fathered no children and all other men averaged mu children, an additive
regression of children on deletion dosage would have slope -q * mu (q = deletion frequency in the group analyzed).
We compare the observed per-allele beta with that sterile prediction for mu = 1.5 and 1.77, and convert the beta into
an implied change for homozygous men under a recessive model (beta / q, i.e. difference = -beta / -q), with its 95%
lower bound as a share of mu = 1.77.
Outputs (results/): panukb_2405.tsv, finngen.tsv
"""
import pandas as pd

from common import DL, MU, VARIANT37, VARIANT38, write_tsv

p = pd.read_csv(DL / "panukb" / "continuous-2405_window.tsv", sep="\t", dtype=str)
row = p[(p["pos"] == str(VARIANT37[1])) & (p["ref"] == VARIANT37[2]) & (p["alt"] == VARIANT37[3])]
assert len(row) == 1, "Pan-UKB row for c.69del not found"
row = row.iloc[0]
rows = []
for g in ["EAS", "EUR", "CSA", "AFR", "AMR", "MID", "meta"]:
    b, se, q = float(row[f"beta_{g}"]), float(row[f"se_{g}"]), float(row[f"af_{g}"])
    r = {"group": g, "af": q, "beta": b, "se": se, "lo95": b - 1.96 * se, "hi95": b + 1.96 * se,
         "neglog10p": float(row[f"neglog10_pval_{g}"])}
    for mu in MU:
        pred = -q * mu
        r[f"pred_sterile_mu{mu}"] = pred
        r[f"z_from_sterile_mu{mu}"] = (b - pred) / se
    r["hom_effect"] = b / q                       # implied homozygote difference (children), recessive model
    r["hom_effect_lo95"] = (b - 1.96 * se) / q
    r["hom_effect_lo95_pct_of_mu"] = 100 * r["hom_effect_lo95"] / MU[1]
    if g != "meta":
        r["low_confidence"] = row[f"low_confidence_{g}"]
    rows.append(r)
pan = pd.DataFrame(rows)
write_tsv(pan, "panukb_2405.tsv")

frows = []
for ep in ("N14_MALEINFERT", "N14_FEMALEINFERT"):
    f = pd.read_csv(DL / "finngen" / f"finngen_R12_{ep}_window.tsv", sep="\t", dtype=str)
    f = f[(f["pos"] == str(VARIANT38[1])) & (f["ref"] == VARIANT38[2]) & (f["alt"] == VARIANT38[3])]
    assert len(f) == 1, f"FinnGen {ep} row for c.69del not found"
    f = f.iloc[0]
    frows.append({"endpoint": ep, "beta": float(f.beta), "se": float(f.sebeta), "p": float(f.pval),
                  "af": float(f.af_alt)})
write_tsv(pd.DataFrame(frows), "finngen.tsv")
print(pan.to_string(index=False))
print(pd.DataFrame(frows).to_string(index=False))
