"""Step 4: what the FinnGen R12 loss-of-function burden test for CAPN2 contains.

Inputs: finngen_R12_lof_variants.txt (the variants pooled per gene) and finngen_R12_lof_sig.txt (burden results with
-log10 p > 3, each with the per-variant results inside the burden) from the public FinnGen R12 bucket.

Output (results/finngen_lof_burden.tsv): one row per endpoint with a CAPN2 burden result: the number of variants in the
CAPN2 burden set, whether the only one is the frameshift p.Ser462AlafsTer44, the burden beta and p, and the
frameshift's own beta and p in the FinnGen R12 summary statistics.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import DL, LOF, RES, write_tsv  # noqa: E402

c, p, r, a = LOF["fs462"].split("-")
FS = f"chr{c}_{p}_{r}_{a}"

sets = {}
for line in open(DL / "finngen_R12_lof_variants.txt"):
    gene, _, vs = line.rstrip("\n").partition("\t")
    sets[gene] = vs.split(",") if vs else []
if "CAPN2" not in sets:
    raise SystemExit("CAPN2 has no FinnGen R12 loss-of-function burden set")
capn2_set = sets["CAPN2"]

rows = []
for line in open(DL / "finngen_R12_lof_sig.txt"):
    x = line.rstrip("\n").split("\t")
    if x[0] == "PHENO" or x[1] != "CAPN2":
        continue
    var = x[6].split(",")
    per = {var[i]: (float(var[i + 1]), float(var[i + 2])) for i in range(0, len(var), 4)}
    if FS not in per:
        raise SystemExit(f"{x[0]}: CAPN2 burden row without the frameshift")
    rows.append(dict(endpoint=x[0], n_variants_in_set=len(capn2_set), set_is_frameshift_only=capn2_set == [FS],
                     burden_beta=float(x[3]), burden_p=10 ** -float(x[4]), frameshift_beta=per[FS][1],
                     frameshift_p=10 ** -per[FS][0]))
if not rows:
    raise SystemExit("no CAPN2 rows in finngen_R12_lof_sig.txt")
B = pd.DataFrame(rows).sort_values("burden_p")
ep = pd.read_csv(RES / "finngen_endpoints.tsv", sep="\t")
ep = ep[ep.key == "fs462"].set_index("endpoint")
B["frameshift_beta_sumstats"] = B.endpoint.map(ep.beta)
B["frameshift_p_sumstats"] = B.endpoint.map(ep.pval)
write_tsv(B, "finngen_lof_burden.tsv")
print(B.to_string(), flush=True)
