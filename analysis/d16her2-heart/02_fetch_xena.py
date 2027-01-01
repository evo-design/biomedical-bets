#!/usr/bin/env python3
"""Fetch expression and copy-number values through the UCSC Xena API and cache them.

- Toil recompute (toil.xenahubs.net, dataset TcgaTargetGtex_rsem_gene_tpm, GENCODE v23, values log2(TPM + 0.001)):
  ERBB2, 11 housekeeping genes and cell-type markers (common.py), for every TCGA and GTEx sample.
- Toil isoform TPM (TcgaTargetGtex_rsem_isoform_tpm) of ENST00000580074, the GENCODE ERBB2 transcript that skips
  exon 16 (a model-based isoform estimate used only as a sensitivity check).
- GISTIC2 thresholded gene-level copy number of ERBB2 (tcga.xenahubs.net, TCGA.PANCAN.sampleMap).
Outputs: DATA/d16her2-heart/xena/toil_genes.tsv.gz, toil_d16_isoform.tsv.gz, gistic_erbb2.tsv.gz
"""
import gzip
import json
from common import *

TOIL, TCGAHUB = "https://toil.xenahubs.net/data/", "https://tcga.xenahubs.net/data/"
XENA.mkdir(parents=True, exist_ok=True)


def q(hub, text):
    return json.loads(fetch(hub, data=text))


def samples(hub, ds):
    s = q(hub, '(map :value (query {:select [:value] :from [:dataset] :join [:field [:= :dataset.id :dataset_id] '
               ':code [:= :field.id :field_id]] :where [:and [:= :dataset.name "%s"] [:= :field.name "sampleID"]]}))' % ds)
    if not s:
        raise SystemExit(f"no samples for {ds}")
    return sorted(s)


def field_like(hub, ds, prefix):
    r = q(hub, '(query {:select [:field.name] :from [:dataset] :join [:field [:= :dataset.id :dataset_id]] '
               ':where [:and [:= :dataset.name "%s"] [:like :field.name "%s%%"]]})' % (ds, prefix))
    names = sorted(x["name"] for x in r)
    if len(names) != 1:
        raise SystemExit(f"{prefix}: expected one field in {ds}, got {names}")
    return names[0]


def values(hub, ds, cols, smp):
    out = {}
    for i in range(0, len(cols), 10):
        part = cols[i:i + 10]
        body = '(fetch [{:table "%s" :columns [%s] :samples [%s]}])' % (
            ds, " ".join(f'"{c}"' for c in part), " ".join(f'"{s}"' for s in smp))
        res = q(hub, body)
        for c, v in zip(part, res):
            out[c] = v
    return pd.DataFrame(out, index=smp)


def gene_ids():
    want = {"ERBB2", *HOUSEKEEPING, *[g for v in MARKERS.values() for g in v]}
    ids = {}
    with gzip.open(GTF, "rt") as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            p = ln.split("\t", 9)
            if p[2] != "gene":
                continue
            name = re.search(r'gene_name "([^"]+)"', p[8]).group(1)
            if name in want:
                ids[name] = re.search(r'gene_id "(ENSG\d+)', p[8]).group(1)
    missing = want - set(ids)
    if missing:
        raise SystemExit(f"genes not in GENCODE v44: {missing}")
    return dict(sorted(ids.items()))


out = XENA / "toil_genes.tsv.gz"
if out.exists():
    print("have", out.name)
else:
    ds = "TcgaTargetGtex_rsem_gene_tpm"
    smp = samples(TOIL, ds)
    ids = gene_ids()
    fields = {g: field_like(TOIL, ds, e + ".") for g, e in ids.items()}
    print(len(smp), "Toil samples;", fields, flush=True)
    v = values(TOIL, ds, list(fields.values()), smp)
    v.columns = list(fields.keys())
    v.index.name = "sample"
    v.sort_index().to_csv(out, sep="\t", float_format="%.4f")
    print(out.name, v.shape, flush=True)

out = XENA / "toil_d16_isoform.tsv.gz"
if out.exists():
    print("have", out.name)
else:
    ds = "TcgaTargetGtex_rsem_isoform_tpm"
    smp = samples(TOIL, ds)
    f = field_like(TOIL, ds, "ENST00000580074.")
    v = values(TOIL, ds, [f], smp)
    v.columns = ["ENST00000580074"]
    v.index.name = "sample"
    v.sort_index().to_csv(out, sep="\t", float_format="%.4f")
    print(out.name, v.shape, flush=True)

out = XENA / "gistic_erbb2.tsv.gz"
if out.exists():
    print("have", out.name)
else:
    ds = "TCGA.PANCAN.sampleMap/Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes"
    smp = samples(TCGAHUB, ds)
    v = values(TCGAHUB, ds, ["ERBB2"], smp)
    v.index.name = "sample"
    v.sort_index().to_csv(out, sep="\t")
    print(out.name, v.shape, flush=True)
