"""SomaScan (aptamer) replication at rs3748770-A: FLRT2 in six cohorts, FLRT1 and FLRT3, the latrophilin aptamer, and
cerebrospinal fluid.

Writes results/somascan.tsv (one row per study and variant), results/somascan_meta.tsv (Stouffer meta-analysis of FLRT2
over the six plasma or serum cohorts, weights sqrt(n), and SD-scale effects), and results/aptamer_windows.tsv (the
strongest association of the latrophilin aptamer at ADGRL2 and at ADGRL3 in the AASK cohort)."""
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, REGIONS, V, at, load, read_json, write_tsv

rec = read_json(DL / "gwascat" / "study_records.json")


def n_of(acc):
    return int(rec[acc]["initial_sample_size"].split(" ")[0].replace(",", ""))


def load_ages(path):
    d = pd.read_csv(path, sep="\t", dtype={"chromosome": str}, low_memory=False)
    for c in ["beta", "standard_error", "effect_allele_frequency", "p_value"]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d["z"] = d["beta"] / d["standard_error"]
    return d


rows = []
studies = REGIONS[~REGIONS.cohort.isin(["UKB-PPP", "Png", "UKB"]) & (REGIONS.chrom == "1")]
for r in studies.itertuples():
    d = load(r.acc, "1")
    for rs in ["rs3748770", "rs3811468"]:
        ch, pos, al = V[rs]
        e = at(d, pos, al)
        if e is None:
            print(f"WARN {rs} absent from {r.acc} ({r.cohort} {r.protein})", file=sys.stderr)
            continue
        e.pop("n")
        rows.append(dict(cohort=r.cohort, protein=r.protein, role=r.role, acc=r.acc, n=n_of(r.acc),
                         trait=rec[r.acc]["disease_trait"], variant=rs, allele=al, **e))
ages = load_ages(DL / "ages" / "GCST90087388_chr1_81790000_81810000.tsv")
for rs in ["rs3748770", "rs3811468"]:
    ch, pos, al = V[rs]
    e = at(ages, pos, al)
    if e is None:
        raise SystemExit(f"{rs} absent from the AGES FLRT2 window")
    e.pop("n")
    rows.append(dict(cohort="AGES", protein="FLRT2", role="SomaScan", acc="GCST90087388", n=n_of("GCST90087388"),
                     trait=rec["GCST90087388"]["disease_trait"], variant=rs, allele=al, **e))
s = pd.DataFrame(rows).sort_values(["role", "protein", "cohort", "acc", "variant"]).reset_index(drop=True)
s["sd_scale_beta"] = s.z / np.sqrt(2 * s.eaf * (1 - s.eaf) * s.n)
write_tsv(s, "somascan.tsv")
pd.set_option("display.width", 220)
print(s[["role", "cohort", "protein", "acc", "variant", "n", "beta", "se", "z", "p", "eaf", "sd_scale_beta"]]
      .round(4).to_string(index=False))

# Meta-analysis of SomaScan FLRT2 at rs3748770-A over the six plasma or serum cohorts
m = s[(s.role == "SomaScan") & (s.protein == "FLRT2") & (s.variant == "rs3748770")].copy()
if len(m) != 6:
    raise SystemExit(f"expected six SomaScan FLRT2 cohorts, got {len(m)}")
zw = (m.z * np.sqrt(m.n)).sum() / math.sqrt(m.n.sum())
olink = pd.read_csv(Path(__file__).resolve().parent / "results" / "olink_variants.tsv", sep="\t")
ob = olink[(olink.cohort == "UKB-PPP") & (olink.protein == "FLRT2") & (olink.variant == "rs3748770")].beta.iloc[0]
se_sd = 1 / np.sqrt(2 * m.eaf * (1 - m.eaf) * m.n)
pooled = (m.sd_scale_beta / se_sd ** 2).sum() / (1 / se_sd ** 2).sum()
exp_z = (ob / se_sd * np.sqrt(m.n)).sum() / math.sqrt(m.n.sum())
meta = pd.DataFrame([dict(n_cohorts=len(m), n_total=int(m.n.sum()), n_positive=int((m.z > 0).sum()), stouffer_z=zw,
                          stouffer_p=2 * norm.sf(abs(zw)), expected_z_at_olink_effect=exp_z,
                          observed_over_expected=zw / exp_z, pooled_sd_scale_beta=pooled, olink_beta=ob,
                          pooled_over_olink=pooled / ob)])
write_tsv(meta, "somascan_meta.tsv")
print(meta.round(4).to_string(index=False))

# Latrophilin aptamer: strongest association at ADGRL2 (chr1 window) and at ADGRL3 (chr4 window), AASK
out = []
for ch, lab in [("1", "ADGRL2 window"), ("4", "ADGRL3 window")]:
    d = load("GCST90235483", ch)
    t = d.loc[d.z.abs().idxmax()]
    out.append(dict(window=lab, n_variants=len(d), top_rsid=t.rsid, top_pos=int(t.base_pair_location), top_z=t.z,
                    top_p=t.p_value, n_p_lt_5e8=int((d.p_value < 5e-8).sum())))
aw = pd.DataFrame(out)
write_tsv(aw, "aptamer_windows.tsv")
print(aw.to_string(index=False))
