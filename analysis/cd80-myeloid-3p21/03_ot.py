"""Fine-mapping of rs758800 in monocyte expression studies, from the Open Targets Platform 26.12 credible sets that
contain it (fetched by 00_fetch_ot.py).

Output: results/ot_monocyte_sets.tsv, one row per credible set for STAB1 or NT5DC2 in unstimulated monocytes
(classical monocytes CL_0000860 or CL_0002057, or monocytes CL_0000576): study, cell type, sample size, lead variant,
posterior probability of rs758800 in the set, and the reported effect (alt allele C for rs758800-led sets).
"""
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
d = pd.read_csv(DATA / "cd80-myeloid-3p21" / "dl" / "opentargets" / "ot2612_rs758800_credible_sets.tsv", sep="\t")
if (d.variantId != "3_52495250_T_C").any():
    raise RuntimeError("unexpected variant in the credible-set extract")
MONO = {"CL_0000860", "CL_0002057", "CL_0000576"}
m = d[d.gene.isin(["STAB1", "NT5DC2"]) & d.biosampleId.isin(MONO) & (d.condition == "naive")
      & d.studyType.isin(["eqtl", "sceqtl"])].copy()
if m.empty:
    raise RuntimeError("no monocyte STAB1 or NT5DC2 credible sets contain rs758800")
m["rs758800_lead"] = m.leadVariantId == "3_52495250_T_C"
m = m[["gene", "projectId", "studyType", "biosampleId", "nSamples", "leadVariantId", "rs758800_lead",
       "posteriorProbability", "reportedBeta", "reportedStandardError", "fineMappingMethod", "credibleSetId"]]
m = m.sort_values(["gene", "posteriorProbability"], ascending=[False, False]).reset_index(drop=True)
m.to_csv(OUT / "ot_monocyte_sets.tsv", sep="\t", index=False, float_format="%.6g")
print(f"{len(d)} credible sets contain rs758800; {len(m)} are STAB1 or NT5DC2 sets in unstimulated monocytes")
print(m.to_string())
