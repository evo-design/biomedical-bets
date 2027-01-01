"""CCL28 at rs3732083-C (GPR1 I307V) and rs4673345-G in other plasma and cerebrospinal fluid cohorts.

Writes results/replication.tsv: one row per cohort and variant (beta in each study's units, SE, z, p, effect allele
frequency, sample size), plus, for cohorts that report standard-deviation units, the z expected if the cohort had the
UKB-PPP effect at its own standard error and its effect as a share of the UKB-PPP effect. The Knight ADRC
African-ancestry betas are not in SD units (their SEs are about 0.3 of those expected for a unit-variance trait at that
sample size and allele frequency), so these two columns are left empty for it; z-scores compare across all cohorts."""
import math
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, V, acc_of, at, load, read_json, write_tsv

COHORTS = [  # cohort key in regions.tsv, label, platform, fluid, betas in SD units
    ("loya", "UK Biobank (UKB-PPP)", "Olink Explore", "plasma", True),
    ("AGES", "AGES-Reykjavik", "SomaScan", "serum", True),
    ("QAT", "Qatar Genome Programme", "SomaScan", "plasma", True),
    ("SOREMEKUN", "Uganda", "Olink Explore", "plasma", True),
    ("KNIGHTAA", "Knight ADRC, African ancestry", "SomaScan", "plasma", False),
    ("SCALLOP", "SCALLOP consortium", "Olink Target-96", "plasma", True),
    ("KALNAP", "Estonian Biobank", "Olink Target-96", "plasma", True),
    ("W24CSF", "CSF, Western et al. 2024", "SomaScan", "CSF", True),
    ("W26CSF", "CSF, Western et al. 2026", "SomaScan", "CSF", True),
]
rec = read_json(DL / "gwascat" / "study_records.json")
ref = {}
rows = []
for key, label, platform, fluid, sd_units in COHORTS:
    acc = acc_of(key, "CCL28", "gpr1wide" if key == "loya" else "gpr1")
    d = load(acc, "2")
    n_text = rec[acc]["initial_sample_size"]
    n = int(n_text.split(" ")[0].replace(",", ""))
    for rs in ["rs3732083", "rs4673345"]:
        ch, pos, al = V[rs]
        e = at(d, pos, al)
        if e is None:
            raise SystemExit(f"{rs} absent from {key} ({acc})")
        if key == "loya":
            ref[rs] = e["beta"]
        # SE relative to that of a unit-variance trait, 1 / sqrt(2 n p (1 - p)); near 1 for SD units
        se_ratio = e["se"] * math.sqrt(2 * n * e["eaf"] * (1 - e["eaf"]))
        if sd_units != (0.7 < se_ratio < 1.4):
            raise SystemExit(f"{key} {rs}: SE ratio {se_ratio:.2f} does not fit sd_units={sd_units}")
        rows.append(dict(cohort=key, label=label, platform=platform, fluid=fluid, acc=acc, n=n,
                         pubmed=rec[acc]["pubmed_id"], variant=rs, allele=al, beta=e["beta"], se=e["se"], z=e["z"],
                         p=e["p"], eaf=e["eaf"], sd_units=sd_units, se_ratio_unit_variance=se_ratio))
rep = pd.DataFrame(rows)
rep["z_expected_ukb_effect"] = [ref[r.variant] / r.se if r.sd_units else float("nan") for r in rep.itertuples()]
rep["share_of_ukb_effect"] = [r.beta / ref[r.variant] if r.sd_units else float("nan") for r in rep.itertuples()]
write_tsv(rep, "replication.tsv")
pd.set_option("display.width", 200)
print(rep[["cohort", "variant", "n", "beta", "se", "z", "p", "z_expected_ukb_effect", "share_of_ukb_effect"]]
      .round(4).to_string(index=False))
