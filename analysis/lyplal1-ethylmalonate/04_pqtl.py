"""Step 04: does rs12080335-C raise LYPLAL1 protein in blood or spinal fluid?

Looks up rs12080335 (C allele) in five SomaScan protein QTL studies of LYPLAL1 (AGES serum, INTERVAL plasma, Knight
ADRC CSF and plasma, AASK serum) and the smallest p in the +-300 kb window of each. Combines the five z values with
an unweighted Stouffer sum as a descriptive summary only, not a formal test (the studies differ in fluid and
scale).

Writes results/pqtl.tsv and results/numbers_04.json.
"""
import numpy as np
import pandas as pd
from scipy import stats

from common import ACCESSION, EA, OA, PQTL, POS, RESULTS, at, dump, load_gwas

rows = []
for k, lab in PQTL.items():
    d = load_gwas(k)
    a = at(d, POS, EA, OA)
    if a is None:
        raise SystemExit(f"rs12080335 not found in {k}")
    rows.append({"file": k, "accession": ACCESSION[k], "cohort": lab, "beta": a["beta"], "se": a["se"], "z": a["z"],
                 "p": a["p"], "eaf_C": a["eaf"], "n": a["n"], "window_min_p": d.p.min(), "n_variants_window": len(d)})
pq = pd.DataFrame(rows)
pq.to_csv(RESULTS / "pqtl.tsv", sep="\t", index=False, float_format="%.6g")
num = {}
for _, r in pq.iterrows():
    num[f"{r.file}_beta"] = round(r.beta, 4)
    num[f"{r.file}_z"] = round(r.z, 2)
    num[f"{r.file}_p"] = float(f"{r.p:.2g}")
    num[f"{r.file}_window_min_p"] = float(f"{r.window_min_p:.2g}")
num["pqtl_n_cohorts"] = len(pq)
num["pqtl_n_positive"] = int((pq.z > 0).sum())
num["pqtl_n_p_lt_1e5"] = int((pq.p < 1e-5).sum())
num["pqtl_primary_threshold"] = 1e-5
s = pq.z.sum() / np.sqrt(len(pq))
num["pqtl_stouffer_z"] = round(float(s), 2)
num["pqtl_stouffer_p"] = float(f"{2 * stats.norm.sf(abs(s)):.2g}")
dump(num, "numbers_04.json")
print(pq.to_string(index=False))
print(num)
