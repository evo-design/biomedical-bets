"""Gene spans: mouse from GENCODE vM23 (gene types of the 10x mm10-2020-A reference), human from GENCODE v44."""
from common import HUMAN_GTF, HUMAN_SPANS, MOUSE_GTF, MOUSE_SPANS, TENX_TYPES, gene_spans

m = gene_spans(MOUSE_GTF)
m = m[m.gene_type.isin(TENX_TYPES)].sort_values("gene_id")
m.to_csv(MOUSE_SPANS, sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
h = gene_spans(HUMAN_GTF)
h = h[(h.gene_type == "protein_coding") & (h.chrom != "chrM")].sort_values("gene_id")
h = h[~h.gene_id.duplicated()]
h.to_csv(HUMAN_SPANS, sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
print(f"mouse genes {len(m)} ({(m.gene_type == 'protein_coding').sum()} protein-coding); human protein-coding {len(h)}")
