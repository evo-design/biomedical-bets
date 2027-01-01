#!/usr/bin/env python3
"""All tests shown on the page; writes numbers.json and results/tests.tsv.

Mantel-Haenszel odds ratios (statsmodels StratifiedTable; strata where a row or column total is zero are dropped):
  saturation mutagenesis maps  exposure carried, outcome wild-type-like, strata gene x map x ClinVar class
                               (P/LP, conflicting, VUS); TP53 alleles enter once per TP53 map
  splicing                     exposure carried, outcome stated splicing / exon edge (<=2 nt) / SpliceAI max delta,
                               strata gene; P/LP alleles without the three index alleles
Adjusted versions add strata: site identity among mammals (<=0.8, >0.8 to 0.95, >0.95) x BLOSUM62 class (>=1 mild,
otherwise severe), or AlphaMissense class.
"""
import json, os, re
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.contingency_tables import StratifiedTable

A = os.path.dirname(os.path.abspath(__file__))
R = f'{A}/results'
rows = []


def mh(D, expo, outcome, strata, name):
    tabs = []
    for _, x in D.groupby(strata, observed=True):
        e, y = x[expo].astype(bool), x[outcome].astype(bool)
        t = np.array([[(e & y).sum(), (e & ~y).sum()], [(~e & y).sum(), (~e & ~y).sum()]], dtype=int)
        if t.sum(1).min() > 0 and t.sum(0).min() > 0:
            tabs.append(t)
    e, y = D[expo].astype(bool), D[outcome].astype(bool)
    out = dict(name=name, exposed_events=int((e & y).sum()), exposed=int(e.sum()),
               unexposed_events=int((~e & y).sum()), unexposed=int((~e).sum()), strata=len(tabs))
    if tabs:
        st = StratifiedTable(tabs)
        lo, hi = st.oddsratio_pooled_confint()
        out.update(OR=float(st.oddsratio_pooled), lo=float(lo), hi=float(hi), p=float(st.test_null_odds().pvalue))
    rows.append(out)
    print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in out.items()}, flush=True)
    return out


def r2(x):
    return round(x, 2)


def orci(o):
    # five decimals, so that values shown on the page at two or three decimals are rounded once, from the exact value
    return {'or': round(o['OR'], 5), 'lo': round(o['lo'], 5), 'hi': round(o['hi'], 5), 'p': float(f"{o['p']:.2g}"), 'strata': o['strata'],
            'carried_events': o['exposed_events'], 'carried': o['exposed'], 'other_events': o['unexposed_events'],
            'other': o['unexposed'],
            'carried_frac': round(o['exposed_events'] / o['exposed'], 3) if o['exposed'] else None,
            'other_frac': round(o['unexposed_events'] / o['unexposed'], 3) if o['unexposed'] else None}


am = pd.read_csv(f'{R}/alphamissense.tsv.gz', sep='\t', dtype={'VariationID': str})
amd = dict(zip(am.VariationID, zip(am.am, am.am_class)))
N = {}

# ============ saturation mutagenesis maps (TP53, MSH2, MLH1, PTEN) ============
cv = pd.read_csv(f'{R}/mave_alleles.tsv.gz', sep='\t', dtype={'VariationID': str})
X = pd.read_csv(f'{R}/mave_scored.tsv.gz', sep='\t', dtype={'VariationID': str, 'assay': str})
cls_n = {c: {'alleles': int((cv.cls == c).sum()), 'carried': int(cv[cv.cls == c].carried.sum())}
         for c in ['BLB', 'VUS', 'CONF', 'PLP']}
for c in cls_n:
    cls_n[c]['frac'] = round(cls_n[c]['carried'] / cls_n[c]['alleles'], 3)
a, b, c_, d = cls_n['BLB']['carried'], cls_n['BLB']['alleles'], cls_n['PLP']['carried'], cls_n['PLP']['alleles']
orf, pf = fisher_exact([[a, b - a], [c_, d - c_]])
N['mave_carriage'] = {'classes': cls_n, 'blb_vs_plp_or': round(orf, 1), 'blb_vs_plp_p': float(f'{pf:.2g}'),
                      'alleles': len(cv), 'genes': 4}
by_gene = {g: {c: {'alleles': int(((cv.GeneSymbol == g) & (cv.cls == c)).sum()),
                   'carried': int(cv[(cv.GeneSymbol == g) & (cv.cls == c)].carried.sum())} for c in cls_n}
           for g in ['TP53', 'MSH2', 'MLH1', 'PTEN']}
N['mave_carriage']['by_gene'] = by_gene
U = cv[cv.carried].copy()
U['n_carriers'] = U.carriers.str.count(';') + 1
N['mave_carriage']['carried_alleles'] = len(U)
N['mave_carriage']['carried_single_species'] = int((U.n_carriers == 1).sum())
N['mave_carriage']['carried_two_or_more_orders'] = int((U.n_groups_carrying >= 2).sum())

Y = X[X.score.notna() & X.cls.isin(['PLP', 'CONF', 'VUS'])].copy()
Y['wt'] = Y.wt_like == 1
Y['am'] = [amd.get(v, (np.nan, None))[0] for v in Y.VariationID]
Y['am_class'] = [amd.get(v, (np.nan, None))[1] for v in Y.VariationID]
Y['cons_bin'] = pd.cut(Y.site_identity, [-0.01, 0.8, 0.95, 1.01], labels=['<=0.8', '0.8-0.95', '>0.95'])  # right-closed bins
Y['bcls'] = np.where(Y.blosum >= 1, 'mild', 'severe')
Y['am_lb'] = Y.am_class == 'likely_benign'
S = ['GeneSymbol', 'assay', 'cls']
mv = {}
mv['all'] = orci(mh(Y, 'carried', 'wt', S, 'map: carried -> wild-type-like'))
for g in ['TP53', 'MSH2', 'PTEN', 'MLH1']:
    mv[g] = orci(mh(Y[Y.GeneSymbol == g], 'carried', 'wt', S, f'map: {g}'))
mv['vus'] = orci(mh(Y[Y.cls == 'VUS'], 'carried', 'wt', S, 'map: VUS only'))
mv['conf'] = orci(mh(Y[Y.cls == 'CONF'], 'carried', 'wt', S, 'map: conflicting only'))
mv['tp53_yeast_only'] = orci(mh(Y[Y.assay != '00000068-b-1'], 'carried', 'wt', S, 'map: TP53 yeast map only'))
mv['tp53_human_cell_only'] = orci(mh(Y[Y.assay != '00001234-0-1'], 'carried', 'wt', S, 'map: TP53 human-cell map only'))
mv['tp53_human_cell_vus'] = orci(mh(Y[(Y.assay == '00000068-b-1') & (Y.cls == 'VUS')], 'carried', 'wt', S,
                                    'map: TP53 human-cell map, VUS'))
mv['identity_blosum'] = orci(mh(Y, 'carried', 'wt', S + ['cons_bin', 'bcls'], 'map: + site identity x BLOSUM strata'))
Ya = Y[Y.am_class.notna()]
mv['am_matched'] = orci(mh(Ya, 'carried', 'wt', S, 'map: AlphaMissense-matched subset'))
mv['am_class'] = orci(mh(Ya, 'carried', 'wt', S + ['am_class'], 'map: + AlphaMissense class strata'))
mv['am_lb_alone'] = orci(mh(Ya, 'am_lb', 'wt', S, 'map: AlphaMissense likely benign -> wild-type-like'))
mv['within_am_lb'] = orci(mh(Ya[Ya.am_lb], 'carried', 'wt', S, 'map: carried, within AlphaMissense likely benign'))
mv['within_am_not_lb'] = orci(mh(Ya[~Ya.am_lb], 'carried', 'wt', S, 'map: carried, within AlphaMissense not likely benign'))
mv['within_am_not_lb_vus'] = orci(mh(Ya[~Ya.am_lb & (Ya.cls == 'VUS')], 'carried', 'wt', S,
                                     'map: carried, VUS within AlphaMissense not likely benign'))
mv['medians'] = {a: {'blb': r2(float(x.median_blb.iloc[0])), 'plp': r2(float(x.median_plp.iloc[0])),
                     'midpoint': r2(float(x.midpoint.iloc[0])), 'gene': x.GeneSymbol.iloc[0]}
                 for a, x in X.groupby('assay')}
mv['rows'] = len(Y)
mv['carried_rows'] = int(Y.carried.sum())
mv['am_matched_rows'] = len(Ya)
N['maps'] = mv
# carried P/LP alleles in the four genes
L = X[X.carried & (X.cls == 'PLP')].drop_duplicates(['GeneSymbol', 'pos', 'alt'])
N['mave_carriage']['carried_plp'] = sorted(f'{g} {r}{p}{a}' for g, r, p, a in zip(L.GeneSymbol, L.ref, L.pos, L.alt))
pten = X[(X.GeneSymbol == 'PTEN') & (X.ref == 'D') & (X.pos == 310) & (X.alt == 'G')]
N['mave_carriage']['pten_d310g'] = {'score': r2(float(pten.score.iloc[0])), 'wt_like': bool(pten.wt_like.iloc[0] == 1),
                                    'carriers': pten.carriers.iloc[0], 'midpoint': r2(float(pten.midpoint.iloc[0]))}

# ============ splicing (P/LP missense in the gene set) ============
sv = pd.read_csv(f'{R}/splice_alleles.tsv.gz', sep='\t', dtype={'VariationID': str})
sai = pd.read_csv(f'{R}/spliceai.tsv.gz', sep='\t', dtype={'VariationID': str})
sv = sv.merge(sai[['VariationID', 'ds']], on='VariationID', how='left')
sv['am'] = [amd.get(v, (np.nan, None))[0] for v in sv.VariationID]
sv['am_class'] = [amd.get(v, (np.nan, None))[1] for v in sv.VariationID]
sv['am_lb'] = sv.am_class == 'likely_benign'
sv['sai2'] = sv.ds >= 0.2
sv['sai5'] = sv.ds >= 0.5
sp = {}
d = sv[(sv.cls == 'PLP') & ~sv.index_allele].copy()
b = sv[(sv.cls == 'BLB') & ~sv.index_allele].copy()
sp['plp_alleles'] = len(d)
sp['plp_carried'] = int(d.carried.sum())
sp['plp_genes'] = int(d.GeneSymbol.nunique())
sp['blb_alleles'] = len(b)
sp['blb_carried'] = int(b.carried.sum())
sp['stated'] = orci(mh(d, 'carried', 'splice_doc', 'GeneSymbol', 'P/LP: carried -> splicing stated by a submitter'))
sp['edge'] = orci(mh(d, 'carried', 'near_junc', 'GeneSymbol', 'P/LP: carried -> within 2 nt of an exon junction'))
sp['edge_blb'] = orci(mh(b, 'carried', 'near_junc', 'GeneSymbol', 'B/LB: carried -> within 2 nt of an exon junction'))
if not sai.VariationID.is_unique:
    raise SystemExit('results/spliceai.tsv.gz has duplicate VariationIDs')
sp['spliceai_selected'] = len(sai)
sp['spliceai_selection_genes'] = int(sai.GeneSymbol.nunique())
sp['spliceai_unscored'] = int(sai.ds.isna().sum())
ds_ = d[d.ds.notna()]
bs_ = b[b.ds.notna()]
sp['spliceai_genes'] = int(ds_.GeneSymbol.nunique())
sp['sai2'] = orci(mh(ds_, 'carried', 'sai2', 'GeneSymbol', 'P/LP: carried -> SpliceAI >= 0.2'))
sp['sai5'] = orci(mh(ds_, 'carried', 'sai5', 'GeneSymbol', 'P/LP: carried -> SpliceAI >= 0.5'))
sp['sai2_blb'] = orci(mh(bs_, 'carried', 'sai2', 'GeneSymbol', 'B/LB sample: carried -> SpliceAI >= 0.2'))
cs = d[d.carried & d.splice_doc]
sp['stated_carried_boilerplate'] = int(cs.splice_boilerplate.sum())
sp['stated_carried_spliceai2'] = int((cs.ds >= 0.2).sum())
sp['stated_carried_list'] = sorted(f'{g} {r}{p}{a}' for g, r, p, a in zip(cs.GeneSymbol, cs.ref, cs.pos, cs.alt))
# kind of evidence for each carried, stated allele, from all of its matching submitter sentences (joined by " || "):
# each sentence is the generic consensus-splice-site sentence, "inconclusive", RNA evidence (RNA analysis, RNA studies,
# RNA-seq, or mRNA), a SpliceAI score, or otherwise a cited study; an allele takes the strongest kind among its
# sentences (RNA evidence, cited study, SpliceAI, inconclusive, generic)
GENERIC = re.compile(r'relatively common cause', re.I)


def sentence_kind(x):
    if GENERIC.search(x):
        return 'generic'
    if 'inconclusive' in x.lower():
        return 'inconclusive'
    if 'RNA' in x:
        return 'rna_analysis'
    if 'spliceai' in x.lower():
        return 'spliceai'
    return 'cited_study'


ORDER = ['rna_analysis', 'cited_study', 'spliceai', 'inconclusive', 'generic']
kind = np.array([min((sentence_kind(x) for x in str(t).split(' || ')), key=ORDER.index) for t in cs.splice_sentence])
sp['stated_carried_kind'] = {k: int((kind == k).sum())
                             for k in ['generic', 'rna_analysis', 'spliceai', 'inconclusive', 'cited_study']}
sp['stated_carried_by_kind'] = {k: sorted(f'{g} {r}{p}{a}' for g, r, p, a, kk in
                                        zip(cs.GeneSymbol, cs.ref, cs.pos, cs.alt, kind) if kk == k) for k in ORDER}
if sp['stated_carried_kind']['generic'] != sp['stated_carried_boilerplate']:
    raise SystemExit('generic-sentence count disagrees with splice_boilerplate')
da = d[d.am_class.notna()]
sp['am_matched'] = len(da)
sp['stated_am_class'] = orci(mh(da, 'carried', 'splice_doc', ['GeneSymbol', 'am_class'], 'P/LP stated | gene x AM class'))
sp['edge_am_class'] = orci(mh(da, 'carried', 'near_junc', ['GeneSymbol', 'am_class'], 'P/LP edge | gene x AM class'))
dsa = ds_[ds_.am_class.notna()]
sp['sai2_am_class'] = orci(mh(dsa, 'carried', 'sai2', ['GeneSymbol', 'am_class'], 'P/LP SpliceAI | gene x AM class'))
sp['stated_am_lb_alone'] = orci(mh(da, 'am_lb', 'splice_doc', 'GeneSymbol', 'P/LP: AM likely benign -> stated'))
dl = da[da.am_lb]
sp['stated_within_am_lb'] = orci(mh(dl, 'carried', 'splice_doc', 'GeneSymbol', 'P/LP within AM likely benign: stated'))
sp['edge_within_am_lb'] = orci(mh(dl, 'carried', 'near_junc', 'GeneSymbol', 'P/LP within AM likely benign: edge'))
sp['sai2_within_am_lb'] = orci(mh(dsa[dsa.am_lb], 'carried', 'sai2', 'GeneSymbol', 'P/LP within AM likely benign: SpliceAI'))
sp['carried_am_lb_frac'] = round(float(da[da.carried].am_lb.mean()), 3)
sp['other_am_lb_frac'] = round(float(da[~da.carried].am_lb.mean()), 3)
# BRCA1 D1818G
x = sv[(sv.GeneSymbol == 'BRCA1') & (sv.ref == 'D') & (sv.pos == 1818) & (sv.alt == 'G')]
if len(x) != 1:
    raise SystemExit('BRCA1 D1818G not found once in the splicing table')
x = x.iloc[0]
sp['brca1_d1818g'] = {'carriers': int(x.n_carriers), 'stated': bool(x.splice_doc),
                      'spliceai': r2(float(x.ds)) if pd.notna(x.ds) else None,
                      'am': r2(float(x.am)) if pd.notna(x.am) else None, 'am_class': x.am_class,
                      'carrier_species': x.carriers}
N['splicing'] = sp
spt = pd.read_csv(f'{A}/species.tsv', sep='\t')
N['proteomes'] = {'total': len(spt), 'species': int(spt.species.nunique()), 'ncbi': int((spt.source == 'NCBI').sum()),
                  'ncbi_species': int(spt[spt.source == 'NCBI'].species.nunique()),
                  'cetacean_species': int(spt[spt.group == 'Cetacea'].species.nunique())}
N['parameters'] = {'window_identity_code_min': 5, 'window_half_width': 7, 'min_mammal_calls': 20, 'edge_nt': 2,
                   'spliceai_low': 0.2, 'spliceai_high': 0.5, 'spliceai_window_nt': 50, 'am_benign_below': 0.34,
                   'am_pathogenic_above': 0.564, 'blb_sample_each': 1500, 'species': N['proteomes']['species'],
                   'proteomes': N['proteomes']['total'],
                   'genes': len([l for l in open(f'{A}/genes.txt') if l.strip()])}
pd.DataFrame(rows).to_csv(f'{R}/tests.tsv', sep='\t', index=False, float_format='%.6g')
with open(f'{A}/numbers.json', 'w') as fh:
    json.dump(N, fh, indent=1, sort_keys=True)
print('wrote numbers.json')
