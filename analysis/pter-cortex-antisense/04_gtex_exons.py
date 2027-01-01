"""GTEx v11 medians: is the brain excess of PTER RNA confined to the exon it shares with C1QL3?

For each GTEx v11 tissue, the median read count on each exon of the PTER collapsed gene model (portal API) is divided
by the exon length; the density of exon 6 (chr10:16,511,046-16,513,733, overlapped by C1QL3) is divided by the density
of exon 3 (a PTER-only coding exon). Outputs results/gtex_exons.tsv with that ratio, the share of summed exon reads that
fall in exon 6, and the median gene TPM of PTER and C1QL3 per tissue.
"""
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
D = DATA / "pter-cortex-antisense" / "gtex"
RES = A / "results"
RES.mkdir(exist_ok=True)
cm = json.load(open(D / "collapsed_v11.json"))["data"]
L = {e["exonId"]: e["end"] - e["start"] + 1 for e in cm}
pos = {e["exonId"]: (e["start"], e["end"]) for e in cm}
E3, E6 = "ENSG00000165983.15_3", "ENSG00000165983.15_6"
assert pos[E6] == (16511046, 16513733), pos[E6]
med = {}
for r in json.load(open(D / "medianExon_v11.json"))["data"]:
    med.setdefault(r["tissueSiteDetailId"], {})[r["exonId"]] = r["median"]
gm = json.load(open(D / "median_gene_v11.json"))["data"]
tpm = {(x["geneSymbol"], x["tissueSiteDetailId"]): x["median"] for x in gm}
rows = []
for t, m in sorted(med.items()):
    if m.get(E3, 0) == 0:
        print("WARNING: no exon-3 reads in", t, file=sys.stderr)
        continue
    rows.append(dict(tissue=t, brain=t.startswith("Brain"), exon3_median=m[E3], exon6_median=m[E6],
                     density_ratio_6_over_3=(m[E6] / L[E6]) / (m[E3] / L[E3]),
                     exon6_share_of_exon_reads=m[E6] / sum(m.values()),
                     PTER_TPM=tpm[("PTER", t)], C1QL3_TPM=tpm[("C1QL3", t)]))
out = pd.DataFrame(rows)
out.to_csv(RES / "gtex_exons.tsv", sep="\t", index=False, float_format="%.6g")
print(out.sort_values("density_ratio_6_over_3", ascending=False).head(16).to_string())
print("non-brain range", out[~out.brain].density_ratio_6_over_3.min(), out[~out.brain].density_ratio_6_over_3.max(),
      "n", int((~out.brain).sum()))
