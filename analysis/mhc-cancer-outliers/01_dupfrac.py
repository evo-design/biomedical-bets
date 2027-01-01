#!/usr/bin/env python3
"""Step 01: genome-wide duplication fraction and contig N50 of the TOGA assemblies behind the MHC class I counts.

dup_frac = share of human genes with at least 2 distinct TOGA query loci (orthologsClassification q_gene, one2zero rows
excluded) among human genes whose TOGA gene-level status is not missing (M) or partly missing (PM). The Source Data's
"Assembly name" column lacks the first character of the TOGA assembly name (for example LdolPat1 for HLdolPat1);
toga_assemblies.tsv records the match. Writes results/dupfrac.tsv.
"""
import gzip

import pandas as pd

from common import HERE, RES, TOGA

RES.mkdir(exist_ok=True)
lst = pd.read_csv(HERE / "toga_assemblies.tsv", sep="\t")
ov = pd.read_csv(TOGA / "overview.table.tsv", sep="\t")
n50 = dict(zip(ov["Assembly name"].str.strip(), pd.to_numeric(ov["contig N50 (bp)"], errors="coerce")))
rows = []
for r in lst.itertuples(index=False):
    p = TOGA / r.dir
    oc = pd.read_csv(p / "orthologsClassification.tsv.gz", sep="\t", usecols=["t_gene", "q_gene", "orthology_class"])
    oc = oc[oc.orthology_class != "one2zero"]
    nloci = oc.groupby("t_gene").q_gene.nunique()
    status = {}
    with gzip.open(p / "loss_summ_data.tsv.gz", "rt") as fh:
        for line in fh:
            if line.startswith("GENE\t"):
                _, g, s = line.rstrip("\n").split("\t")[:3]
                status[g] = s
    if not status:
        raise SystemExit(f"no GENE rows in {p}")
    notm = sorted(g for g, s in status.items() if s not in ("M", "PM"))
    nl = nloci.reindex(notm).fillna(0)
    rows.append(dict(Species=r.species, assembly=r.assembly, contig_n50=n50.get(r.assembly), n_genes_scored=len(notm),
                     n_genes_multi=int((nl >= 2).sum()), dup_frac=float((nl >= 2).mean())))
out = pd.DataFrame(rows).sort_values("Species")
if out.contig_n50.isna().any():
    raise SystemExit(f"no contig N50 for {list(out.assembly[out.contig_n50.isna()])}")
out.to_csv(RES / "dupfrac.tsv", sep="\t", index=False, float_format="%.6g")
print(out.describe().to_string())
