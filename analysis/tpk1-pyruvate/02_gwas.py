"""Step 02: metabolite and protein associations at the TPK1 locus.

Reads the harmonized GWAS Catalog files fetched by fetch_data.sh and orients every effect to the T allele of the two
UK Biobank leads: rs10232406 (7:144831518 A>T, alanine lead) and rs7806443 (7:144851977 C>T, pyruvate lead).

Writes
  results/ukb_region.tsv        alanine and pyruvate association across chr7:144.60-145.10 Mb (UK Biobank)
  results/ukb_20_measures.tsv   20 UK Biobank NMR measures at both leads
  results/cohorts.tsv           alanine, pyruvate, lactate, keto acids and TPK1 protein at both leads in the other studies
  results/gwas_summary.json     values used by 04_numbers.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
DL = DATA / "tpk1-pyruvate" / "dl" / "gwascat"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
LEADS = {"rs10232406": (144831518, "A", "T"), "rs7806443": (144851977, "C", "T")}


def read(path):
    d = pd.read_csv(path, sep="\t", dtype={"chromosome": str})
    if d.empty:
        raise RuntimeError(f"no rows in {path}")
    return d


def at(d, rsid, label):
    """Effect of the T allele of a lead variant (row matched by position and alleles)."""
    pos, ref, alt = LEADS[rsid]
    r = d[(d.chromosome == "7") & (d.base_pair_location == pos)]
    r = r[((r.effect_allele == alt) & (r.other_allele == ref)) | ((r.effect_allele == ref) & (r.other_allele == alt))]
    if len(r) != 1:
        raise RuntimeError(f"{label}: {len(r)} rows for {rsid}")
    r = r.iloc[0]
    sign = 1.0 if r.effect_allele == alt else -1.0
    beta, se = sign * float(r.beta), float(r.standard_error)
    eaf = float(r.effect_allele_frequency) if sign > 0 else 1 - float(r.effect_allele_frequency)
    p = float(r.p_value)
    if "neg_log_10_p_value" in r and not pd.isna(r.neg_log_10_p_value):
        mlog10p = float(r.neg_log_10_p_value)
    else:
        # from z when P underflows (files write 5e-324 for P below double precision)
        mlog10p = -np.log10(p) if p > 1e-300 else float(-(np.log(2) + stats.norm.logsf(abs(beta / se))) / np.log(10))
    return {"beta": beta, "se": se, "z": beta / se, "p": p, "mlog10p": mlog10p, "eaf_T": eaf,
            "n": float(r.n) if "n" in r and not pd.isna(r.get("n")) else np.nan}


# ------------------------------------------------------------------ UK Biobank, 20 NMR measures (Zoodsma et al. 2025)
meas = pd.read_csv(HERE / "ukb_nmr_gwas.tsv", sep="\t")
rows = []
for t, acc in meas.itertuples(index=False):
    d = read(DL / f"ukb_{acc}.tsv")
    for rs in LEADS:
        rows.append({"study": "UK Biobank", "measure": t, "accession": acc, "variant": rs, **at(d, rs, acc)})
ukb = pd.DataFrame(rows).sort_values(["variant", "measure"]).reset_index(drop=True)
ukb.to_csv(RES / "ukb_20_measures.tsv", sep="\t", index=False, float_format="%.6g")

# regional association for the plot (alanine, pyruvate)
reg = []
for t in ["Alanine", "Pyruvate"]:
    acc = meas.set_index("trait").loc[t, "accession"]
    d = read(DL / f"ukb_{acc}.tsv")
    d = d[d.chromosome == "7"].copy()
    reg.append(pd.DataFrame({"measure": t, "pos": d.base_pair_location, "rsid": d.rsid, "mlog10p": d.neg_log_10_p_value,
                             "beta": d.beta, "effect_allele": d.effect_allele, "eaf": d.effect_allele_frequency}))
reg = pd.concat(reg).sort_values(["measure", "pos", "rsid"]).reset_index(drop=True)
reg.to_csv(RES / "ukb_region.tsv", sep="\t", index=False, float_format="%.6g")

# ------------------------------------------------------------------ other cohorts and the TPK1 protein
other = [("33 cohorts", "Alanine", "meta_alanine_GCST90301943"), ("33 cohorts", "Pyruvate", "meta_pyruvate_GCST90302073"),
         ("33 cohorts", "Lactate", "meta_lactate_GCST90301990"),
         ("CLSA", "Alanine", "clsa_alanine_GCST90200431"), ("CLSA", "Pyruvate", "clsa_pyruvate_GCST90200430"),
         ("CLSA", "Lactate", "clsa_lactate_GCST90200408"),
         ("CLSA", "3-Methyl-2-oxobutyrate", "clsa_3mob_GCST90199677"),
         ("CLSA", "3-Methyl-2-oxovalerate", "clsa_3mov_GCST90199631"),
         ("CLSA", "4-Methyl-2-oxopentanoate", "clsa_4mop_GCST90199655"),
         ("CLSA", "Alpha-ketoglutarate", "clsa_akg_GCST90200455"),
         ("UKB-PPP", "TPK1 protein", "ukbppp_tpk1_GCST90470943")]
rows = []
for study, m, f in other:
    d = read(DL / f"{f}.tsv")
    for rs in LEADS:
        rows.append({"study": study, "measure": m, "accession": f.split("_")[-1], "variant": rs, **at(d, rs, f)})
coh = pd.DataFrame(rows).sort_values(["variant", "study", "measure"]).reset_index(drop=True)
coh.to_csv(RES / "cohorts.tsv", sep="\t", index=False, float_format="%.6g")

# ------------------------------------------------------------------ summary
U = ukb[ukb.variant == "rs10232406"].set_index("measure")
bonf = 0.05 / len(meas)
S = {
    "n_measures": int(len(meas)), "bonferroni": bonf,
    "gw_measures": sorted(U.index[U.p <= 5e-8]), "bonf_measures": sorted(U.index[U.p <= bonf]),
    "ukb_n": float(U.loc["Alanine", "n"]),
    "lead_alanine": {"rsid": "rs10232406", "pos": LEADS["rs10232406"][0]},
    "lead_pyruvate_pos": int(reg[reg.measure == "Pyruvate"].sort_values("mlog10p", ascending=False).iloc[0].pos),
    "lead_pyruvate_rsid": str(reg[reg.measure == "Pyruvate"].sort_values("mlog10p", ascending=False).iloc[0].rsid),
    "region_max": {t: float(reg[reg.measure == t].mlog10p.max()) for t in ["Alanine", "Pyruvate"]},
}
json.dump(S, open(RES / "gwas_summary.json", "w"), indent=1, sort_keys=True)
print(json.dumps(S, indent=1))
print(coh[coh.variant == "rs10232406"][["study", "measure", "beta", "se", "p"]].to_string())
