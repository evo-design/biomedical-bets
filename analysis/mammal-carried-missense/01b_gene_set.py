#!/usr/bin/env python3
"""Rebuild the 3,369-gene set (genes.txt) from its public sources and check it against the committed list.

The gene set is the union of
  1. cancerhotspots.org v2 genes: genes with an SNV hotspot (sheet "SNV-hotspots", numeric position, first listed
     variant residue not a stop) whose reference residue matches the MANE Select protein at that position;
  2. TCGA MC3 hotspot genes: genes with a residue mutated (missense; FILTER PASS, wga, or native_wga_mix, the calls
     kept in the MC3 PanCanAtlas set; one count per patient and protein change) in at least 5 patients and with a Benjamini-Hochberg q below 0.01 under a binomial test against a uniform
     spread of the gene's missense mutations over its MANE Select protein (m = total length of all genes with a
     MANE-matched missense mutation); calls whose reference residue does not match MANE are dropped;
  3. OncoKB cancer genes whose symbol is a MANE Select gene;
  4. one control gene, HAS2 (a residue-extraction control: naked mole-rat HAS2 differs from other mammals at two
     conserved asparagines).
Symbols in cancerhotspots.org and MC3 are mapped to current HGNC symbols through previous and alias symbols when
they are not MANE symbols themselves (only when the mapping is unique).

Inputs (DATA = ${BB_DATA:-data}/mammal-carried-missense):
  geneset/hotspots_v2.xls              cancerhotspots.org v2 (needs the xlrd package)
  geneset/mc3.v0.2.8.PUBLIC.maf.gz     TCGA MC3 public MAF (GDC)
  geneset/cancerGeneList.txt           OncoKB cancer gene list (the analysis used the list of December 26, 2026)
  geneset/hgnc_complete_set.txt        HGNC complete set (the analysis used the release of December 18, 2026)
  work/proteomes/HUMAN_MANE.faa        MANE Select proteins (01_prep_proteomes.py)
Outputs:
  results/gene_set.tsv  one row per gene with its source flags
The step stops with an error if the rebuilt set differs from genes.txt (for example, after OncoKB or HGNC update
their lists); genes.txt stays the input of the later steps.
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import binom

A = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.environ.get('BB_DATA', 'data'), 'mammal-carried-missense')
G = f'{DATA}/geneset'
R = f'{A}/results'
os.makedirs(R, exist_ok=True)
MIN_PATIENTS, MAX_Q = 5, 0.01
CONTROLS = ['HAS2']
MC3_FILTERS = ['PASS', 'wga', 'native_wga_mix']  # MC3 calls without any other filter flag


def read_fasta(fp):
    name, seq = None, []
    for line in open(fp):
        line = line.rstrip()
        if line.startswith('>'):
            if name:
                yield name, ''.join(seq)
            name, seq = line[1:], []
        else:
            seq.append(line)
    if name:
        yield name, ''.join(seq)


mane = {n.split('|')[1]: s for n, s in read_fasta(f'{DATA}/work/proteomes/HUMAN_MANE.faa')}
print('MANE genes', len(mane))

hg = pd.read_csv(f'{G}/hgnc_complete_set.txt', sep='\t', dtype=str, usecols=['symbol', 'prev_symbol', 'alias_symbol'])
alias = {}
for col in ['prev_symbol', 'alias_symbol']:
    for sym, names in zip(hg['symbol'], hg[col]):
        if isinstance(names, str):
            for a in names.split('|'):
                alias.setdefault(a, set()).add(sym)


def resolve(sym):
    if sym in mane:
        return sym
    c = [x for x in alias.get(sym, ()) if x in mane]
    return c[0] if len(c) == 1 else None


def ref_matches(gene, pos, ref):
    s = mane.get(gene) if isinstance(gene, str) else None
    return s is not None and pos <= len(s) and s[pos - 1] == ref


# 1. cancerhotspots.org v2
v = pd.read_excel(f'{G}/hotspots_v2.xls', sheet_name='SNV-hotspots')
v = v[v.Amino_Acid_Position.astype(str).str.match(r'^\d+$')].copy()
v['pos'] = v.Amino_Acid_Position.astype(int)
v['ref'] = v.Reference_Amino_Acid.str.split(':').str[0]
v['alt'] = v.Variant_Amino_Acid.str.split(':').str[0]
v['gene'] = v.Hugo_Symbol.map(resolve)
v = v[v.alt != '*']
v['match'] = [ref_matches(g, p, r) for g, p, r in zip(v.gene, v.pos, v.ref)]
v2_genes = set(v.loc[v.match, 'gene'])
print(f'cancerhotspots.org v2: {v.Hugo_Symbol.nunique()} genes, {len(v2_genes)} with a MANE-matched hotspot')

# 2. TCGA MC3 hotspots
m = pd.read_csv(f'{G}/mc3.v0.2.8.PUBLIC.maf.gz', sep='\t', dtype=str, low_memory=False,
                usecols=['Hugo_Symbol', 'Variant_Classification', 'Tumor_Sample_Barcode', 'HGVSp_Short', 'FILTER'])
m = m[m.FILTER.isin(MC3_FILTERS) & (m.Variant_Classification == 'Missense_Mutation')].copy()
mm = m.HGVSp_Short.str.extract(r'^p\.([A-Z])(\d+)([A-Z])$')
m['ref'], m['pos'], m['alt'] = mm[0], pd.to_numeric(mm[1]), mm[2]
print(f'MC3 missense rows kept {len(m)}; unparsable protein changes {int(m.ref.isna().sum())}')
m = m.dropna(subset=['ref'])
m['pos'] = m.pos.astype(int)
m['patient'] = m.Tumor_Sample_Barcode.str[:12]
m = m.drop_duplicates(['patient', 'Hugo_Symbol', 'pos', 'alt'])
gmap = {g: resolve(g) for g in m.Hugo_Symbol.unique()}
m['gene'] = m.Hugo_Symbol.map(gmap)
r = (m.groupby(['Hugo_Symbol', 'gene', 'pos', 'ref', 'alt'], dropna=False)
     .agg(n=('patient', 'nunique')).reset_index())
r = r[[ref_matches(g, p, x) for g, p, x in zip(r.gene, r.pos, r.ref)]]
res = r.groupby(['gene', 'pos', 'ref']).agg(n_res=('n', 'sum')).reset_index()
gtot = r.groupby('gene').n.sum()
res['n_gene'] = res.gene.map(gtot)
res['L'] = res.gene.map(lambda g: len(mane[g]))
res['p'] = binom.sf(res.n_res - 1, res.n_gene, 1.0 / res.L)
mtot = int(sum(len(mane[g]) for g in gtot.index))
order = np.argsort(res.p.values, kind='stable')
ranks = np.empty(len(order))
ranks[order] = np.arange(1, len(order) + 1)
q = res.p.values * mtot / ranks
qs = np.minimum.accumulate(q[order][::-1])[::-1]
qq = np.empty(len(q))
qq[order] = np.minimum(qs, 1)
res['q'] = qq
hs = res[(res.n_res >= MIN_PATIENTS) & (res.q < MAX_Q)]
mc3_genes = set(hs.gene)
print(f'MC3 hotspots (>= {MIN_PATIENTS} patients, q < {MAX_Q}, m = {mtot}): {len(hs)} residues in {len(mc3_genes)} genes')

# 3. OncoKB
onc = pd.read_csv(f'{G}/cancerGeneList.txt', sep='\t', dtype=str)
onc_all = set(onc['Hugo Symbol'])
onc_genes = onc_all & set(mane)
print(f'OncoKB: {len(onc_all)} genes, {len(onc_genes)} in MANE')

genes = sorted(v2_genes | mc3_genes | onc_genes | set(CONTROLS))
out = pd.DataFrame({'gene': genes})
out['cancerhotspots_v2'] = out.gene.isin(v2_genes).astype(int)
out['mc3_hotspot'] = out.gene.isin(mc3_genes).astype(int)
out['oncokb'] = out.gene.isin(onc_genes).astype(int)
out['control'] = out.gene.isin(CONTROLS).astype(int)
out.to_csv(f'{R}/gene_set.tsv', sep='\t', index=False)
committed = set(l.strip() for l in open(f'{A}/genes.txt') if l.strip())
print(f'rebuilt gene set: {len(genes)} genes; genes.txt: {len(committed)}')
if set(genes) != committed:
    extra, missing = sorted(set(genes) - committed), sorted(committed - set(genes))
    sys.exit(f'rebuilt gene set differs from genes.txt: {len(extra)} extra {extra[:20]}, '
             f'{len(missing)} missing {missing[:20]}')
print('rebuilt gene set equals genes.txt')
