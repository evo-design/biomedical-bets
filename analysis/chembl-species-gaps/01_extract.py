"""Step 1: extract human, mouse, and rat single-protein targets and every activity with a pChEMBL value from ChEMBL 37.

Reads the ChEMBL 37 SQLite database read-only and writes parquet tables to <data>/chembl-species-gaps/extract/:
targets (single-component SINGLE PROTEIN targets of the three species, with sequences and gene-symbol synonyms),
acts (activities with a pChEMBL value on those targets, with the parent compound), censored (activities reported only
as a bound, such as IC50 > 10 uM, without a pChEMBL value), assays, docs, and hierarchy.
No filter beyond pChEMBL is applied here, so that filters can be set in step 2.
Usage (from the repository root): python analysis/chembl-species-gaps/01_extract.py
"""
import os
import sqlite3
import time

import pandas as pd

DATA = os.environ.get('BB_DATA', 'data')
DB = f'{DATA}/chembl-species-gaps/chembl/chembl_37.db'
OUT = f'{DATA}/chembl-species-gaps/extract'
os.makedirs(OUT, exist_ok=True)
if not os.path.exists(DB):
    raise FileNotFoundError(f'{DB} not found; run analysis/chembl-species-gaps/fetch_data.sh first')
con = sqlite3.connect(f'file:{DB}?mode=ro&immutable=1', uri=True)
t0 = time.time()

t = pd.read_sql("""
SELECT td.tid, td.chembl_id AS target_chembl_id, td.pref_name, td.tax_id, tc.component_id, cs.accession, cs.sequence
FROM target_dictionary td
JOIN target_components tc ON td.tid = tc.tid
JOIN component_sequences cs ON tc.component_id = cs.component_id
WHERE td.target_type = 'SINGLE PROTEIN' AND td.tax_id IN (9606, 10090, 10116)
""", con)
n = t.groupby('tid').component_id.transform('size')
t = t[n == 1].copy()
syn = pd.read_sql("SELECT component_id, component_synonym FROM component_synonyms WHERE syn_type = 'GENE_SYMBOL'", con)
syn['s'] = syn.component_synonym.str.upper().str.strip()
t['symbols'] = t.component_id.map(syn.groupby('component_id').s.apply(lambda x: '|'.join(sorted(set(x)))))
t.to_parquet(f'{OUT}/targets.parquet', index=False)
print('targets', len(t), t.tax_id.value_counts().to_dict(), round(time.time() - t0), flush=True)

tids = ','.join(map(str, t.tid))
acts = pd.read_sql(f"""
SELECT a.activity_id, a.molregno, a.standard_type, a.standard_relation, a.pchembl_value, a.data_validity_comment,
       a.potential_duplicate, a.assay_id, s.doc_id, s.tid, s.assay_type, s.confidence_score
FROM activities a JOIN assays s ON a.assay_id = s.assay_id
WHERE a.pchembl_value IS NOT NULL AND s.tid IN ({tids})
""", con)
print('activities with a pChEMBL value on these targets', len(acts), round(time.time() - t0), flush=True)
mh = pd.read_sql("SELECT molregno, parent_molregno FROM molecule_hierarchy", con)
acts = acts.merge(mh, on='molregno', how='left')
acts['parent'] = acts.parent_molregno.fillna(acts.molregno).astype('int64')
acts = acts.drop(columns=['parent_molregno'])
acts.to_parquet(f'{OUT}/acts.parquet', index=False)

# values reported only as a bound carry no pChEMBL; kept separately for the check of censored measurements in step 2
cens = pd.read_sql(f"""
SELECT a.activity_id, a.molregno, a.standard_type, a.standard_relation, a.data_validity_comment, a.potential_duplicate,
       a.assay_id, s.doc_id, s.tid, s.assay_type, s.confidence_score, s.variant_id
FROM activities a JOIN assays s ON a.assay_id = s.assay_id
WHERE a.pchembl_value IS NULL AND a.standard_relation IN ('>', '>=', '<', '<=') AND a.standard_value IS NOT NULL
  AND s.tid IN ({tids})
""", con)
cens = cens.merge(mh, on='molregno', how='left')
cens['parent'] = cens.parent_molregno.fillna(cens.molregno).astype('int64')
cens.drop(columns=['parent_molregno']).to_parquet(f'{OUT}/censored.parquet', index=False)
print('censored activities on these targets', len(cens), round(time.time() - t0), flush=True)

aids = acts.assay_id.unique()
asy = pd.read_sql("""SELECT s.assay_id, s.doc_id, s.tid, s.assay_type, s.confidence_score, s.bao_format, b.label AS bao_label,
                     s.variant_id, s.assay_cell_type, s.assay_tissue, s.assay_organism, s.assay_tax_id, s.description, s.src_id
                     FROM assays s LEFT JOIN bioassay_ontology b ON s.bao_format = b.bao_id""", con)
asy = asy[asy.assay_id.isin(aids)]
asy.to_parquet(f'{OUT}/assays.parquet', index=False)
docs = pd.read_sql("SELECT doc_id, year, doc_type, journal, pubmed_id, src_id FROM docs", con)
docs.to_parquet(f'{OUT}/docs.parquet', index=False)
print('assays', len(asy), 'docs', len(docs), round(time.time() - t0), flush=True)
