#!/usr/bin/env python3
"""Look up AlphaMissense (hg38) for every allele in results/mave_alleles.tsv.gz and results/splice_alleles.tsv.gz,
and parse the SpliceAI output VCFs.

AlphaMissense: key chr:pos:ref:alt; the row whose protein_variant equals the ClinVar protein change is used (alleles
whose protein numbering disagrees get no score). Classes: likely_benign (<0.34), ambiguous, likely_pathogenic (>0.564).
SpliceAI: the maximum of the four delta scores for the allele's own gene (any gene if the own gene is not annotated).
Outputs results/alphamissense.tsv.gz (VariationID, am, am_class) and results/spliceai.tsv.gz (VariationID, GeneSymbol,
ds; one row per allele selected for SpliceAI, ds empty when SpliceAI gave no score).
"""
import glob, gzip, os, re
import numpy as np
import pandas as pd

A = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.environ.get('BB_DATA', 'data'), 'mammal-carried-missense')
R = f'{A}/results'

m4 = pd.read_csv(f'{R}/mave_alleles.tsv.gz', sep='\t', dtype={'VariationID': str, 'PositionVCF': str, 'Chromosome': str})
m4['key'] = 'chr' + m4.Chromosome + ':' + m4.PositionVCF + ':' + m4.ReferenceAlleleVCF + ':' + m4.AlternateAlleleVCF
sp = pd.read_csv(f'{R}/splice_alleles.tsv.gz', sep='\t', dtype={'VariationID': str, 'PositionVCF': str, 'Chromosome': str})
al = pd.concat([m4[['VariationID', 'key', 'ref', 'pos', 'alt']], sp[['VariationID', 'key', 'ref', 'pos', 'alt']]])
al = al.drop_duplicates('VariationID')
keys = set(al.key.dropna())
hits = {}
n = 0
with gzip.open(f'{DATA}/alphamissense/AlphaMissense_hg38.tsv.gz', 'rt') as fh:
    for line in fh:
        if line[0] == '#':
            continue
        n += 1
        f = line.split('\t', 4)
        k = f'{f[0]}:{f[1]}:{f[2]}:{f[3]}'
        if k in keys:
            g = line.rstrip('\n').split('\t')
            hits.setdefault(k, []).append((g[7], float(g[8]), g[9]))
print('AlphaMissense rows scanned', n, '; allele keys found', len(hits), 'of', len(keys))
if n < 60_000_000:
    raise SystemExit('AlphaMissense table looks truncated')
am, amc = [], []
for k, r, p, a in zip(al.key, al.ref, al.pos, al.alt):
    s, c = np.nan, None
    for pv, score, cls in hits.get(k, []):
        if pv == f'{r}{p}{a}':
            s, c = score, cls
            break
    am.append(s)
    amc.append(c)
al['am'] = am
al['am_class'] = amc
print('alleles with a matching AlphaMissense score', int(al.am_class.notna().sum()), 'of', len(al))
al[['VariationID', 'am', 'am_class']].to_csv(f'{R}/alphamissense.tsv.gz', sep='\t', index=False, compression={'method': 'gzip', 'mtime': 0})

# SpliceAI
sel = pd.read_csv(f'{DATA}/work/spliceai/selected.tsv', sep='\t', dtype={'VariationID': str})
ds, nvar = {}, 0
for f in sorted(glob.glob(f'{DATA}/work/spliceai/out*.vcf')):
    for line in open(f):
        if line.startswith('#'):
            continue
        nvar += 1
        x = line.rstrip('\n').split('\t')
        m = re.search(r'SpliceAI=([^;\t]+)', x[7])
        if not m:
            continue
        best = {}
        for e in m.group(1).split(','):
            q = e.split('|')
            if len(q) < 6 or q[2] == '.':
                continue
            best[q[1]] = max(float(v) for v in q[2:6])
        if best:
            ds[x[2]] = best
print('SpliceAI output variants', nvar, '; scored', len(ds), '; selected', len(sel))
if nvar < len(sel):
    raise SystemExit('SpliceAI output has fewer variants than selected')
sel['ds'] = [ds[v].get(g, max(ds[v].values())) if v in ds else np.nan for v, g in zip(sel.VariationID, sel.GeneSymbol)]
print('selected alleles without a SpliceAI score', int(sel.ds.isna().sum()))
sel[['VariationID', 'GeneSymbol', 'ds']].to_csv(f'{R}/spliceai.tsv.gz', sep='\t', index=False, compression={'method': 'gzip', 'mtime': 0})
