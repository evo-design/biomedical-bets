"""Step 2: same-paper human-versus-rodent potency gaps in ChEMBL 37, by which species a paper assayed on more compounds.

Inputs: the parquet tables of step 1. Outputs in analysis/chembl-species-gaps/results/: pairs.tsv (human-rodent
ortholog target pairs), species_targets.tsv and null_<name>.tsv (target-level gap tables), doc_level.tsv and
pairdoc_table.tsv (testing-order tables), selection.tsv (selection check per paper and target pair),
target_medians.tsv (target-level medians in all and in balanced papers), and analysis.json (headline statistics).

Definitions.
- Ortholog pairs: a mouse or rat single-protein target that shares a ChEMBL gene-symbol synonym with a human target,
  with global identity at least 0.5 (BLOSUM62, gap open -10, extend -0.5; identical residues / human length).
- Activities kept: relation '=', no data-validity flag (or 'Manually validated'), standard type not 'Potency', binding
  or functional assays, confidence score 9, not a potential duplicate, no variant protein.
- Same-paper gap (delta) = median pChEMBL at the human target minus median pChEMBL at the rodent ortholog, for one parent
  compound in one document with the same standard type (and, for the matched-format scan, the same assay type and BAO
  format). Positive delta = more potent at human.
- Target-level hit: >= 5 compounds and >= 2 documents, |median delta| >= 1, Benjamini-Hochberg q < 0.05 (Wilcoxon), and
  >= 2 documents whose median delta has the same sign and |value| >= 0.5.
- Same-paper human-human nulls: the same rule applied to two assays of one human target in one paper. 'first2' takes
  the first two assays per compound by assay id with a random orientation per assay pair (seed 1); 'randpair' takes one
  random assay pair sharing a compound per target, paper, and format (seed 253); 'nearpair' is randpair restricted to pairs
  with the same assay cell type and description word-set Jaccard >= 0.8. A cross-paper null ('xpaper') applies the same
  rule to one compound's values on one human target in two different papers (first two papers by identifier, random
  orientation per paper pair, seed 7), with the paper pair as the unit of the two-paper agreement rule.
- Testing order: a paper is human-major if it assayed more distinct compounds on its human targets (of the ortholog
  pairs) than on its rodent ones, rodent-major if the reverse, equal otherwise. Doc level: median of compound-level
  deltas per paper. Pair-doc level: the same, counting compounds on the specific human and rodent target pair.
- Balanced pair-docs: the human and rodent target were assayed on exactly the same compound set in that paper.
- Selection check: in each human-major (rodent-major) pair-doc with >= 2 tested and >= 2 untested compounds, median
  potency at the first species of compounds also assayed on the second species minus that of compounds not assayed.
Usage (from the repository root): python analysis/chembl-species-gaps/02_analysis.py
"""
import json
import os
import re
import time

import numpy as np
import pandas as pd
from Bio import Align
from Bio.Align import substitution_matrices
from scipy.stats import binomtest, fisher_exact, mannwhitneyu, spearmanr, wilcoxon
from statsmodels.stats.multitest import multipletests

DATA = os.environ.get('BB_DATA', 'data')
D = f'{DATA}/chembl-species-gaps/extract'
OUT = 'analysis/chembl-species-gaps/results'
os.makedirs(OUT, exist_ok=True)
T0 = time.time()
RES = {}


def log(*a):
    print(f'[{time.time() - T0:7.0f}s]', *a, flush=True)


SP = {10090: 'mouse', 10116: 'rat'}
t = pd.read_parquet(f'{D}/targets.parquet')
acts0 = pd.read_parquet(f'{D}/acts.parquet')
asy = pd.read_parquet(f'{D}/assays.parquet')
docs = pd.read_parquet(f'{D}/docs.parquet')[['doc_id', 'year']]
asy['bao_label'] = asy.bao_label.fillna('NA')
acts0 = acts0.merge(asy[['assay_id', 'bao_label', 'variant_id', 'assay_cell_type', 'description']], on='assay_id', how='left')
acts0['potential_duplicate'] = acts0.potential_duplicate.fillna(0)
acts0 = acts0.merge(docs, on='doc_id', how='left')
log('activities loaded', len(acts0))
if len(acts0) == 0:
    raise RuntimeError('no activities loaded; check step 1')

# ---------------- ortholog pairs
al = Align.PairwiseAligner()
al.substitution_matrix = substitution_matrices.load('BLOSUM62')
al.open_gap_score, al.extend_gap_score, al.mode = -10, -0.5, 'global'
OK = set('ARNDCQEGHILKMFPSTWYV')


def clean(s):
    return ''.join(c if c in OK else 'X' for c in s)


used = set(acts0.tid)
tt = t[t.tid.isin(used)]
hum, rod = tt[tt.tax_id == 9606], tt[tt.tax_id.isin(SP)]
sym2h = {}
for r in hum.itertuples():
    for s in str(r.symbols).split('|'):
        if s and s not in ('NONE', 'NAN'):
            sym2h.setdefault(s, set()).add(r.tid)
rows = []
for r in rod.itertuples():
    c = set()
    for s in str(r.symbols).split('|'):
        c |= sym2h.get(s, set())
    for h in c:
        hs = hum[hum.tid == h].iloc[0]
        a, b = clean(hs.sequence), clean(r.sequence)
        aln = al.align(a, b)[0]
        m = sum(1 for (s1, e1), (s2, e2) in zip(*aln.aligned) for i in range(e1 - s1) if a[s1 + i] == b[s2 + i])
        rows.append(dict(htid=h, stid=r.tid, species=SP[r.tax_id], h_acc=hs.accession, s_acc=r.accession,
                         h_sym=hs.symbols, identity=m / len(a)))
pairs = pd.DataFrame(rows)
pairs = pairs[pairs.identity >= 0.5].copy()
pairs.to_csv(f'{OUT}/pairs.tsv', sep='\t', index=False)
RES['pairs'] = pairs.species.value_counts().to_dict()
log('ortholog pairs', RES['pairs'])
HT = set(pairs.htid)
ST = set(pairs.stid)


def filt(a):
    f = ((a.standard_relation == '=') & (a.data_validity_comment.isna() | (a.data_validity_comment == 'Manually validated')) &
         (a.standard_type != 'Potency') & a.assay_type.isin(['B', 'F']) & (a.confidence_score == 9) &
         (a.potential_duplicate == 0) & a.variant_id.isna())
    return a[f & (a.tid.isin(HT) | a.tid.isin(ST))].copy()


def pair_rows(a, matched=True):
    keys = ['parent', 'tid', 'doc_id', 'standard_type'] + (['assay_type', 'bao_label'] if matched else [])
    g = a.groupby(keys).pchembl_value.median().rename('p').reset_index()
    jk = [k for k in keys if k != 'tid']
    H = g[g.tid.isin(HT)].rename(columns={'tid': 'htid', 'p': 'ph'})
    S = g[g.tid.isin(ST)].rename(columns={'tid': 'stid', 'p': 'ps'})
    j = H.merge(S, on=jk).merge(pairs[['htid', 'stid', 'species']], on=['htid', 'stid'])
    j['delta'] = j.ph - j.ps
    return j


def wil(x):
    x = np.asarray(x)
    if (x != 0).sum() == 0:
        return 1.0
    return wilcoxon(x, zero_method='wilcox').pvalue


def target_stats(rows, keys, unit='doc_id'):
    out = []
    for k, d in rows.groupby(keys):
        cd = d.groupby('parent').delta.median()
        n = len(cd)
        um = d.groupby(unit).delta.median()
        med = float(cd.median())
        same = int(((np.sign(um) == np.sign(med)) & (um.abs() >= 0.5)).sum()) if med != 0 else 0
        out.append(dict(zip(keys, k if isinstance(k, tuple) else (k,)), n_cpd=n, n_units=d[unit].nunique(), median_delta=med,
                        frac_ge1=float((cd.abs() >= 1).mean()), p=wil(cd.values) if n >= 5 else np.nan, same=same))
    o = pd.DataFrame(out)
    if len(o) == 0:
        return o
    e = o.n_cpd >= 5
    o['q'] = np.nan
    if e.sum():
        o.loc[e, 'q'] = multipletests(o.loc[e, 'p'].fillna(1), method='fdr_bh')[1]
    o['eligible'] = (o.n_cpd >= 5) & (o.n_units >= 2)
    o['hit'] = o.eligible & (o.median_delta.abs() >= 1) & (o.q < 0.05) & (o.same >= 2)
    return o


def null_first2(a, matched=True, seed=1):
    rng = np.random.default_rng(seed)
    keys = ['parent', 'tid', 'doc_id', 'standard_type'] + (['assay_type', 'bao_label'] if matched else [])
    h = a[a.tid.isin(HT)].groupby(keys + ['assay_id']).pchembl_value.median().reset_index().sort_values(keys + ['assay_id'])
    h['k'] = h.groupby(keys).cumcount()
    A = h[h.k == 0].drop(columns='k').rename(columns={'assay_id': 'aa', 'pchembl_value': 'pa'})
    B = h[h.k == 1].drop(columns='k').rename(columns={'assay_id': 'ab', 'pchembl_value': 'pb'})
    M = A.merge(B, on=keys)
    M['akey'] = M.doc_id.astype(str) + '_' + M.aa.astype(str) + '_' + M.ab.astype(str)
    ok = pd.Series(rng.integers(0, 2, M.akey.nunique()), index=M.akey.unique())
    M['delta'] = np.where(M.akey.map(ok) == 1, M.pa - M.pb, M.pb - M.pa)
    return M


def toks(s):
    s = re.sub(r'[0-9]', ' ', str(s).lower())
    return frozenset(w for w in re.split(r'[^a-z]+', s) if w)


def null_pairs(a, matched=True, near=False, seed=253):
    rng = np.random.default_rng(seed)
    keys = ['tid', 'doc_id', 'standard_type'] + (['assay_type', 'bao_label'] if matched else [])
    h = a[a.tid.isin(HT)].groupby(keys + ['assay_id', 'parent']).pchembl_value.median().reset_index()
    ainfo = asy.set_index('assay_id')
    rows = []
    for k, d in h.groupby(keys):
        aids = d.assay_id.unique()
        if len(aids) < 2:
            continue
        cs = {x: set(d.parent[d.assay_id == x]) for x in aids}
        cand = []
        for i in range(len(aids)):
            for j2 in range(i + 1, len(aids)):
                x, y = aids[i], aids[j2]
                if not (cs[x] & cs[y]):
                    continue
                if near:
                    cx, cy = str(ainfo.at[x, 'assay_cell_type']), str(ainfo.at[y, 'assay_cell_type'])
                    if cx != cy:
                        continue
                    tx, ty = toks(ainfo.at[x, 'description']), toks(ainfo.at[y, 'description'])
                    if len(tx | ty) == 0 or len(tx & ty) / len(tx | ty) < 0.8:
                        continue
                cand.append((x, y))
        if not cand:
            continue
        x, y = cand[rng.integers(0, len(cand))]
        if rng.integers(0, 2) == 1:
            x, y = y, x
        dx = d[d.assay_id == x].set_index('parent').pchembl_value
        dy = d[d.assay_id == y].set_index('parent').pchembl_value
        for p in dx.index.intersection(dy.index):
            rows.append(dict(zip(keys, k), parent=p, aa=x, ab=y, delta=float(dx[p] - dy[p])))
    return pd.DataFrame(rows)


def counts(ts_species, ts_nulls):
    out = {}
    for sp in ['mouse', 'rat']:
        d = ts_species[ts_species.species == sp]
        out[sp] = [int(d.hit.sum()), int(d.eligible.sum())]
    out['pooled'] = [out['mouse'][0] + out['rat'][0], out['mouse'][1] + out['rat'][1]]
    fx = {}
    for nm, n in ts_nulls.items():
        out[nm] = [int(n.hit.sum()), int(n.eligible.sum())]
        for sp in ['mouse', 'rat', 'pooled']:
            h1, e1 = out[sp]
            h0, e0 = out[nm]
            r = fisher_exact([[h1, e1 - h1], [h0, e0 - h0]])
            fx[f'{sp}_vs_{nm}'] = dict(OR=float(r.statistic), p=float(r.pvalue))
    return out, fx


# ---------------- equal-rate scan (matched format)
A0 = filt(acts0)
log('filtered activities on paired targets', len(A0))
j0 = pair_rows(A0, True)
ts0 = target_stats(j0, ['htid', 'stid', 'species']).merge(pairs[['htid', 'stid', 'species', 'h_sym', 'identity']],
                                                          on=['htid', 'stid', 'species'], how='left')
nulls = {'first2': target_stats(null_first2(A0, True), ['tid']),
         'randpair': target_stats(null_pairs(A0, True, near=False), ['tid']),
         'nearpair': target_stats(null_pairs(A0, True, near=True), ['tid'])}
cnt, fx = counts(ts0, nulls)
ts0.to_csv(f'{OUT}/species_targets.tsv', sep='\t', index=False)
for nm, n in nulls.items():
    n.to_csv(f'{OUT}/null_{nm}.tsv', sep='\t', index=False)
el = ts0[ts0.eligible]
hits = ts0[ts0.hit]
# share leaning toward human among eligible pairs with a nonzero median gap (every hit has a nonzero gap)
base = float((el.median_delta > 0).sum() / (el.median_delta != 0).sum())
npos = int((hits.median_delta > 0).sum())
RES['equal_rate'] = dict(matched_rows=len(j0), counts=cnt, fisher=fx,
                         hits=hits.sort_values('median_delta')[['h_sym', 'species', 'n_cpd', 'n_units', 'median_delta']].values.tolist(),
                         hit_direction=dict(human_preferring=npos, n=len(hits), base_rate_positive=base,
                                            p_one_sided=float(binomtest(npos, len(hits), base, alternative='greater').pvalue)),
                         null_hit_direction={nm: [int((n[n.hit].median_delta > 0).sum()), int((n[n.hit].median_delta < 0).sum())]
                                             for nm, n in nulls.items()})
# a human target can have a hit in both mouse and rat; count each human target once (human-favoring if all its hits are)
hh = hits.groupby('htid').median_delta.agg(lambda v: bool((v > 0).all()))
RES['equal_rate']['hit_direction_by_human_target'] = dict(
    human_preferring=int(hh.sum()), n=int(len(hh)),
    p_one_sided=float(binomtest(int(hh.sum()), int(len(hh)), base, alternative='greater').pvalue))
log('equal-rate scan', cnt)


def null_xpaper(a, seed=7):
    """Cross-paper human-human null: one compound's values on one human target in two different papers (same standard
    type, assay type, and format; the first two papers by identifier, with a random orientation per paper pair)."""
    rng = np.random.default_rng(seed)
    keys = ['parent', 'tid', 'standard_type', 'assay_type', 'bao_label']
    h = a[a.tid.isin(HT)].groupby(keys + ['doc_id']).pchembl_value.median().reset_index().sort_values(keys + ['doc_id'])
    h['k'] = h.groupby(keys).cumcount()
    A = h[h.k == 0].drop(columns='k').rename(columns={'doc_id': 'da', 'pchembl_value': 'pa'})
    B = h[h.k == 1].drop(columns='k').rename(columns={'doc_id': 'db', 'pchembl_value': 'pb'})
    M = A.merge(B, on=keys)
    M['dpair'] = M.da.astype(str) + '_' + M.db.astype(str)
    ok = pd.Series(rng.integers(0, 2, M.dpair.nunique()), index=M.dpair.unique())
    M['delta'] = np.where(M.dpair.map(ok) == 1, M.pa - M.pb, M.pb - M.pa)
    return M


# the same tenfold rule on the cross-paper null; the unit of the two-paper agreement rule is the paper pair
xp = target_stats(null_xpaper(A0), ['tid'], unit='dpair')
xp.to_csv(f'{OUT}/null_xpaper.tsv', sep='\t', index=False)
xh, xe = int(xp.hit.sum()), int(xp.eligible.sum())
fr = fisher_exact([[cnt['pooled'][0], cnt['pooled'][1] - cnt['pooled'][0]], [xh, xe - xh]])
RES['equal_rate']['xpaper'] = dict(hits=xh, eligible=xe, OR=float(fr.statistic), p=float(fr.pvalue))
log('cross-paper null', RES['equal_rate']['xpaper'])

# ---------------- replication of signed target-level gaps across disjoint periods
per = {'le2010': A0.year <= 2010, 'ge2011': A0.year >= 2011}


def tmed(rows, keys, mincpd=3):
    c = rows.groupby(keys + ['parent']).delta.median().reset_index()
    g = c.groupby(keys).delta.agg(['median', 'size'])
    return g[g['size'] >= mincpd]['median']


s1 = tmed(pair_rows(A0[per['le2010']], True), ['htid', 'stid', 'species'])
s2 = tmed(pair_rows(A0[per['ge2011']], True), ['htid', 'stid', 'species'])
both = pd.concat([s1.rename('p1'), s2.rename('p2')], axis=1).dropna()
r_s = spearmanr(both.p1, both.p2)
a1 = tmed(null_first2(A0[per['le2010']], True), ['tid'])
a2 = tmed(null_first2(A0[per['ge2011']], True), ['tid'])
bb = pd.concat([a1.rename('p1'), a2.rename('p2')], axis=1).dropna()
r_n = spearmanr(bb.p1.abs(), bb.p2.abs())
RES['replication'] = dict(species_signed=dict(n=len(both), rho=float(r_s.statistic), p=float(r_s.pvalue)),
                          null_first2_abs=dict(n=len(bb), rho=float(r_n.statistic), p=float(r_n.pvalue)))
both.reset_index().to_csv(f'{OUT}/replication_species.tsv', sep='\t', index=False)
log('replication', RES['replication'])

# ---------------- testing order (any format, same paper)
ju = pair_rows(A0, False)
c = ju.groupby(['parent', 'htid', 'stid', 'species', 'doc_id']).delta.median().reset_index()
cnt_ = A0.copy()
cnt_['is_h'] = cnt_.tid.isin(HT)
dc = cnt_.groupby(['doc_id', 'is_h']).parent.nunique().unstack(fill_value=0).rename(columns={True: 'n_h', False: 'n_r'}).reset_index()
x = c.merge(dc, on='doc_id')
x['dtype'] = np.where(x.n_r > x.n_h, 'rodent_major', np.where(x.n_h > x.n_r, 'human_major', 'equal'))
dl = x.groupby(['doc_id', 'dtype']).delta.median().reset_index().merge(docs, on='doc_id', how='left')
dl.to_csv(f'{OUT}/doc_level.tsv', sep='\t', index=False)
TO = {}
# ChEMBL document types of the papers in the testing-order comparison (journal articles, patents, deposited data sets)
dtp = pd.read_parquet(f'{D}/docs.parquet')[['doc_id', 'doc_type']]
TO['doc_types'] = {k: int(v) for k, v in dl.merge(dtp, on='doc_id', how='left').doc_type.value_counts().items()}
for nm in ['human_major', 'rodent_major', 'equal']:
    TO[f'doc_{nm}'] = dict(n=int((dl.dtype == nm).sum()), median=float(dl[dl.dtype == nm].delta.median()))
TO['doc_mw_p'] = float(mannwhitneyu(dl[dl.dtype == 'human_major'].delta, dl[dl.dtype == 'rodent_major'].delta, alternative='greater').pvalue)

ph = A0.groupby(['tid', 'doc_id']).parent.agg(lambda s: frozenset(s))
pd_rows = []
for (h, s, sp, doc), d in c.groupby(['htid', 'stid', 'species', 'doc_id']):
    hs, ss = ph.get((h, doc), frozenset()), ph.get((s, doc), frozenset())
    pd_rows.append(dict(htid=h, stid=s, species=sp, doc_id=doc, n_h=len(hs), n_s=len(ss), balanced=(hs == ss),
                        med=float(d.groupby('parent').delta.median().median()), n_pair=d.parent.nunique()))
PD = pd.DataFrame(pd_rows).merge(docs, on='doc_id', how='left')
PD['dtype'] = np.where(PD.n_s > PD.n_h, 'rodent_major', np.where(PD.n_h > PD.n_s, 'human_major', 'equal'))
PD.to_csv(f'{OUT}/pairdoc_table.tsv', sep='\t', index=False)


def pd_order(q):
    o = {nm: dict(n=int((q.dtype == nm).sum()), median=float(q[q.dtype == nm].med.median())) for nm in ['human_major', 'rodent_major', 'equal']}
    o['mw_p'] = float(mannwhitneyu(q[q.dtype == 'human_major'].med, q[q.dtype == 'rodent_major'].med, alternative='greater').pvalue)
    return o


TO['pairdoc'] = pd_order(PD)
for sp in ['mouse', 'rat']:
    TO[f'pairdoc_{sp}'] = pd_order(PD[PD.species == sp])
TO['pairdoc_le2010'] = pd_order(PD[PD.year <= 2010])
TO['pairdoc_ge2011'] = pd_order(PD[PD.year >= 2011])
RES['testing_order'] = TO
log('testing order', TO)

# ---------------- target-level medians in all papers and in balanced pair-docs
cb = c.merge(PD[['htid', 'stid', 'species', 'doc_id', 'balanced', 'year']], on=['htid', 'stid', 'species', 'doc_id'])
TM = {}
tm_rows = []
for label, sub in [('all', cb), ('balanced', cb[cb.balanced])]:
    for sp in ['mouse', 'rat']:
        b = sub[sub.species == sp]
        bk = b.groupby('htid').filter(lambda d: d.parent.nunique() >= 3)
        tm = bk.groupby('htid').delta.median()
        nz = int((tm != 0).sum())
        TM[f'{label}_{sp}'] = dict(n_docs=int(bk.doc_id.nunique()), n_targets=len(tm), median=float(tm.median()),
                                   pos=int((tm > 0).sum()), neg=int((tm < 0).sum()),
                                   sign_p=float(binomtest(int((tm > 0).sum()), nz).pvalue))
        tm_rows += [dict(set=label, species=sp, htid=k, median_delta=v) for k, v in tm.items()]
pd.DataFrame(tm_rows).to_csv(f'{OUT}/target_medians.tsv', sep='\t', index=False)
RES['target_medians'] = TM
log('target medians', TM)

# ---------------- selection check
hp = A0.groupby(['tid', 'doc_id', 'parent']).pchembl_value.median()
sel = []
for r in PD[PD.dtype != 'equal'].itertuples():
    first, second = (r.htid, r.stid) if r.dtype == 'human_major' else (r.stid, r.htid)
    try:
        pf = hp.loc[(first, r.doc_id)]
    except KeyError:
        continue
    tested = set(ph.get((second, r.doc_id), frozenset()))
    a_t = pf[pf.index.isin(tested)]
    a_u = pf[~pf.index.isin(tested)]
    if len(a_t) >= 2 and len(a_u) >= 2:
        sel.append(dict(htid=r.htid, stid=r.stid, species=r.species, doc_id=r.doc_id, dtype=r.dtype, n_tested=len(a_t),
                        n_untested=len(a_u), diff=float(a_t.median() - a_u.median())))
SEL = pd.DataFrame(sel)
SEL.to_csv(f'{OUT}/selection.tsv', sep='\t', index=False)
SC = {}
for k in ['human_major', 'rodent_major']:
    v = SEL[SEL.dtype == k]['diff'].to_numpy()
    SC[k] = dict(n=len(v), median=float(np.median(v)), pos=int((v > 0).sum()), neg=int((v < 0).sum()),
                 sign_p=float(binomtest(int((v > 0).sum()), int((v != 0).sum())).pvalue))
    # one value per paper (median over its paper-target pairs), since pairs from one paper share compounds
    pv = SEL[SEL.dtype == k].groupby('doc_id')['diff'].median().to_numpy()
    SC[k]['per_paper'] = dict(n=len(pv), pos=int((pv > 0).sum()), neg=int((pv < 0).sum()),
                              sign_p=float(binomtest(int((pv > 0).sum()), int((pv != 0).sum())).pvalue))
RES['selection'] = SC
log('selection', SC)

# ---------------- censored values
# Values reported only as a bound (for example IC50 > 10 uM) carry no pChEMBL and are left out above, so a compound
# measured only that way on a target counts as not tested on it. Recount with such records (same filters) as tests:
# the selection check with these compounds moved to the tested group, and the paper-level testing order with them
# added to each paper's compound counts.
cz = pd.read_parquet(f'{D}/censored.parquet')
cz = cz[(cz.data_validity_comment.isna() | (cz.data_validity_comment == 'Manually validated')) &
        (cz.standard_type != 'Potency') & cz.assay_type.isin(['B', 'F']) & (cz.confidence_score == 9) &
        (cz.potential_duplicate.fillna(0) == 0) & cz.variant_id.isna() & (cz.tid.isin(HT) | cz.tid.isin(ST))]
pc = cz.groupby(['tid', 'doc_id']).parent.agg(lambda s: frozenset(s))
sel2, n_moved = [], 0
for r in PD[PD.dtype != 'equal'].itertuples():
    first, second = (r.htid, r.stid) if r.dtype == 'human_major' else (r.stid, r.htid)
    try:
        pf = hp.loc[(first, r.doc_id)]
    except KeyError:
        continue
    t_eq = set(ph.get((second, r.doc_id), frozenset()))
    tested = t_eq | set(pc.get((second, r.doc_id), frozenset()))
    # share of untested compounds with a bound on the second species, over the pairs of the selection check above
    # (the same pairs whose untested compounds make up untested_total)
    if pf.index.isin(t_eq).sum() >= 2 and (~pf.index.isin(t_eq)).sum() >= 2:
        n_moved += int((pf.index.isin(tested) & ~pf.index.isin(t_eq)).sum())
    a_t, a_u = pf[pf.index.isin(tested)], pf[~pf.index.isin(tested)]
    if len(a_t) >= 2 and len(a_u) >= 2:
        sel2.append(dict(dtype=r.dtype, diff=float(a_t.median() - a_u.median())))
SEL2 = pd.DataFrame(sel2)
CZ = dict(n_records=len(cz), untested_with_censored=n_moved, untested_total=int(SEL.n_untested.sum()))
for k in ['human_major', 'rodent_major']:
    v = SEL2[SEL2.dtype == k]['diff'].to_numpy()
    CZ[f'selection_{k}'] = dict(n=len(v), median=float(np.median(v)), pos=int((v > 0).sum()), neg=int((v < 0).sum()),
                                sign_p=float(binomtest(int((v > 0).sum()), int((v != 0).sum())).pvalue))
cnt2 = pd.concat([A0[['doc_id', 'tid', 'parent']], cz[['doc_id', 'tid', 'parent']]])
cnt2['is_h'] = cnt2.tid.isin(HT)
dc2 = cnt2.groupby(['doc_id', 'is_h']).parent.nunique().unstack(fill_value=0).rename(columns={True: 'n_h', False: 'n_r'}).reset_index()
x2 = c.merge(dc2, on='doc_id')
x2['dtype'] = np.where(x2.n_r > x2.n_h, 'rodent_major', np.where(x2.n_h > x2.n_r, 'human_major', 'equal'))
dl2 = x2.groupby(['doc_id', 'dtype']).delta.median().reset_index()
for nm in ['human_major', 'rodent_major', 'equal']:
    CZ[f'doc_{nm}'] = dict(n=int((dl2.dtype == nm).sum()), median=float(dl2[dl2.dtype == nm].delta.median()))
CZ['doc_mw_p'] = float(mannwhitneyu(dl2[dl2.dtype == 'human_major'].delta, dl2[dl2.dtype == 'rodent_major'].delta,
                                    alternative='greater').pvalue)
RES['censored'] = CZ
log('censored values counted as tests', CZ)

json.dump(RES, open(f'{OUT}/analysis.json', 'w'), indent=1, default=str)
log('done')
