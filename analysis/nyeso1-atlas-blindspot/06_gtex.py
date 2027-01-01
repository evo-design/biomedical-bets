"""Step 6: GTEx v8 testis medians from the portal API: gene TPM (RNA-SeQC, which counts uniquely mapped reads) and the
sum of the per-transcript median TPMs (RSEM, which shares multi-mapping reads between transcripts).

Writes results/gtex_testis.tsv
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, RES, write_tsv  # noqa: E402

gene = json.load(open(DL / "gtex" / "median_gene_testis.json"))["data"]
tx = json.load(open(DL / "gtex" / "median_transcript_testis.json"))["data"]
rows = []
for g in sorted({d["geneSymbol"] for d in gene}):
    gm = [d for d in gene if d["geneSymbol"] == g and d["tissueSiteDetailId"] == "Testis"]
    tm = [d for d in tx if d["geneSymbol"] == g and d["tissueSiteDetailId"] == "Testis"]
    if len(gm) != 1 or not tm:
        raise ValueError(f"{g}: unexpected GTEx records ({len(gm)} gene, {len(tm)} transcript)")
    rows.append(dict(gene=g, gencode_id=gm[0]["gencodeId"], gene_median_TPM=f"{gm[0]['median']:.3f}",
                     transcripts=len(tm), transcript_median_sum_TPM=f"{sum(d['median'] for d in tm):.2f}",
                     ratio=f"{sum(d['median'] for d in tm) / gm[0]['median']:.1f}"))
write_tsv(RES / "gtex_testis.tsv", rows)
for r in rows:
    print(r)
