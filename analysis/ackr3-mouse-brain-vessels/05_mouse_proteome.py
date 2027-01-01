"""ACKR3 in an independent mouse brain microvessel proteome (PRIDE PXD038483; Seman et al. 2023).

The mzIdentML file lists every database protein with at least one peptide match and every peptide-spectrum match
(PSM). A PSM counts toward a gene when it passes the file's threshold and maps to a protein whose description names
the gene (GN=). Endothelial and mural marker proteins are reported for scale.

    python3 analysis/ackr3-mouse-brain-vessels/05_mouse_proteome.py
"""
import collections
import gzip
import re
import xml.etree.ElementTree as ET

import pandas as pd

from common import IN, log, write

TARGETS = ["Ackr3", "Cxcl12", "Cxcr4", "Cldn5", "Pecam1", "Cdh5", "Pdgfrb", "Acta2"]
dbseq, pe2db = {}, {}
gene_pep, gene_psm = collections.defaultdict(set), collections.Counter()
with gzip.open(IN / "pride" / "PXD038483.mzid.gz") as fh:
    for _, el in ET.iterparse(fh, events=("end",)):
        tag = el.tag.split("}")[-1]
        if tag == "DBSequence":
            desc = ""
            for c in el:
                if c.tag.endswith("cvParam") and "description" in (c.get("name") or ""):
                    desc = c.get("value") or ""
            m = re.search(r"GN=(\S+)", desc)
            dbseq[el.get("id")] = m.group(1) if m else "ACC:" + (el.get("accession") or "")
            el.clear()
        elif tag == "PeptideEvidence":
            pe2db[el.get("id")] = (el.get("dBSequence_ref"), el.get("peptide_ref"))
            el.clear()
        elif tag == "SpectrumIdentificationItem":
            if el.get("passThreshold") in ("true", None):
                genes = set()
                for c in el:
                    if c.tag.endswith("PeptideEvidenceRef"):
                        db, pep = pe2db.get(c.get("peptideEvidence_ref"), (None, None))
                        if db is not None:
                            g = dbseq.get(db, "?")
                            genes.add(g)
                            gene_pep[g].add(pep)
                for g in genes:
                    gene_psm[g] += 1
            el.clear()
        elif tag in ("SpectrumIdentificationResult", "Peptide"):
            el.clear()
allg = set(dbseq.values())
rows = [dict(gene=g, in_database_matches=g in allg, n_peptides=len(gene_pep.get(g, ())), n_psm=gene_psm.get(g, 0))
        for g in TARGETS]
rows.append(dict(gene="(genes with any PSM)", in_database_matches=True, n_peptides=-1, n_psm=len(gene_psm)))
df = pd.DataFrame(rows)
write(df, "mouse_microvessel_proteome.tsv")
log(df.to_string())
