"""Step 1 (SLURM): slim the public BindingDB table and extract ChEMBL 37 potency tables.

(a) Streams BindingDB_All.tsv out of the Zenodo zip (md5 checked) and keeps single-chain human, mouse, and rat targets
    with a Ki, IC50, Kd, or EC50 value (raw strings; qualified values are dropped later). Writes bindingdb_slim.tsv.gz.
(b) From the ChEMBL 37 SQLite file: exact Ki and IC50 values (nM, no validity comment, not flagged as duplicates) on
    human, rat, and mouse single-protein targets, as the median per parent compound, document, gene symbol, species,
    and type (chembl37_panels_agg.tsv.gz); and every activity on human and mouse 11beta-HSD1 with its assay and
    document (chembl37_hsd1_rows.tsv.gz).
"""
import gzip
import hashlib
import io
import sqlite3
import zipfile

import pandas as pd

from common import BINDINGDB_MD5, BINDINGDB_ZIP, CHEMBL_AGG, CHEMBL_DB, CHEMBL_HSD, HSD_ACC, SLIM

# ---------- (a) BindingDB ----------
h = hashlib.md5()
with open(BINDINGDB_ZIP, "rb") as f:
    for b in iter(lambda: f.read(1 << 24), b""):
        h.update(b)
if h.hexdigest() != BINDINGDB_MD5:
    raise SystemExit(f"BindingDB zip md5 {h.hexdigest()} != {BINDINGDB_MD5}")
print("md5 ok", flush=True)

SP = {"Homo sapiens": "HUMAN", "Mus musculus": "MOUSE", "Rattus norvegicus": "RAT"}
with zipfile.ZipFile(BINDINGDB_ZIP) as z, z.open("BindingDB_All.tsv") as fb, gzip.open(SLIM, "wt", compresslevel=4) as o:
    f = io.TextIOWrapper(fb, encoding="utf-8", errors="replace", newline="")
    hdr = f.readline().rstrip("\r\n").split("\t")

    def col(name):  # first column with this exact header (single-chain targets use the first block)
        return hdr.index(name)

    c_org = col("Target Source Organism According to Curator or DataSource")
    c_nch = col("Number of Protein Chains in Target (>1 implies a multichain complex)")
    c_rec = col("UniProt (SwissProt) Recommended Name of Target Chain")
    c_acc = col("UniProt (SwissProt) Primary ID of Target Chain")
    keep = [col("BindingDB Reactant_set_id"), col("BindingDB MonomerID"), col("ChEMBL ID of Ligand"), col("Target Name"),
            c_rec, c_acc, c_org, col("PMID"), col("Patent Number"),
            col("Ki (nM)"), col("IC50 (nM)"), col("Kd (nM)"), col("EC50 (nM)")]
    vals = keep[-4:]
    o.write("\t".join(["rsid", "mon", "chembl", "tname", "rec", "acc", "sp", "pmid", "patent",
                       "Ki", "IC50", "Kd", "EC50"]) + "\n")
    n = k = 0
    for line in f:
        n += 1
        t = line.rstrip("\r\n").split("\t")
        if len(t) <= max(keep):
            continue
        s = SP.get(t[c_org])
        if not s or t[c_nch].strip() != "1" or not t[c_acc].strip() or not t[c_rec].strip():
            continue
        if not any(t[c].strip() for c in vals):
            continue
        row = [t[c].strip() for c in keep]
        row[6] = s
        o.write("\t".join(row) + "\n")
        k += 1
print(f"BindingDB rows read {n}, kept {k}", flush=True)

# ---------- (b) ChEMBL 37 ----------
con = sqlite3.connect(f"file:{CHEMBL_DB.resolve()}?mode=ro", uri=True)
q = """
SELECT mh.parent_molregno AS parent, a.molregno, a.doc_id, a.assay_id, td.tax_id, cs.accession,
       a.standard_type, a.standard_value AS v
FROM activities a
JOIN assays s ON a.assay_id = s.assay_id
JOIN target_dictionary td ON s.tid = td.tid
JOIN target_components tc ON td.tid = tc.tid
JOIN component_sequences cs ON tc.component_id = cs.component_id
LEFT JOIN molecule_hierarchy mh ON a.molregno = mh.molregno
WHERE td.target_type = 'SINGLE PROTEIN' AND td.tax_id IN (9606, 10116, 10090)
  AND a.standard_type IN ('Ki', 'IC50') AND a.standard_relation = '=' AND a.standard_units = 'nM'
  AND a.standard_value > 0 AND a.data_validity_comment IS NULL
  AND (a.potential_duplicate IS NULL OR a.potential_duplicate = 0)
"""
y = pd.read_sql_query(q, con)
print("ChEMBL Ki/IC50 rows", len(y), flush=True)
sym = pd.read_sql_query("""SELECT cs.accession, upper(syn.component_synonym) AS sym
 FROM component_sequences cs JOIN component_synonyms syn ON cs.component_id = syn.component_id
 WHERE syn.syn_type = 'GENE_SYMBOL' AND cs.tax_id IN (9606, 10116, 10090)""", con).drop_duplicates()
ns = sym.groupby("accession").sym.nunique()
sym1 = sym[sym.accession.isin(ns[ns.eq(1)].index)].drop_duplicates("accession")  # accessions with one gene symbol
y = y.merge(sym1, on="accession", how="inner")
y["parent"] = y.parent.fillna(y.molregno).astype("int64")
agg = (y.groupby(["parent", "doc_id", "sym", "tax_id", "standard_type"])
        .agg(v=("v", "median"), n=("v", "size"), n_assay=("assay_id", "nunique")).reset_index())
agg = agg.sort_values(["sym", "tax_id", "standard_type", "doc_id", "parent"]).reset_index(drop=True)
agg.to_csv(CHEMBL_AGG, sep="\t", index=False)
print("ChEMBL aggregated rows", len(agg), flush=True)

acc = ",".join(f"'{a}'" for a in HSD_ACC)
q = f"""
SELECT a.activity_id, a.molregno, mh.parent_molregno, a.doc_id, a.assay_id,
       a.standard_type, a.standard_relation, a.standard_value, a.standard_units, a.data_validity_comment,
       a.potential_duplicate, s.chembl_id AS assay_chembl, s.description AS assay_description, s.bao_format,
       cs.accession, d.pubmed_id, md.chembl_id AS mol_chembl
FROM activities a
JOIN assays s ON a.assay_id = s.assay_id
JOIN target_dictionary td ON s.tid = td.tid
JOIN target_components tc ON td.tid = tc.tid
JOIN component_sequences cs ON tc.component_id = cs.component_id
JOIN molecule_dictionary md ON a.molregno = md.molregno
LEFT JOIN molecule_hierarchy mh ON a.molregno = mh.molregno
LEFT JOIN docs d ON a.doc_id = d.doc_id
WHERE td.target_type = 'SINGLE PROTEIN' AND cs.accession IN ({acc})
"""
x = pd.read_sql_query(q, con)
x["code"] = x.accession.map(HSD_ACC)
x = x.sort_values("activity_id").reset_index(drop=True)
x.to_csv(CHEMBL_HSD, sep="\t", index=False)
print("ChEMBL 11beta-HSD1 rows", len(x), x.code.value_counts().to_dict(), flush=True)
