"""Step 3: collect the numbers shown on the page into numbers.json, from results/analysis.json and the result tables.

Usage (from the repository root): python analysis/chembl-species-gaps/03_numbers.py
"""
import json
import math

A = 'analysis/chembl-species-gaps'
R = json.load(open(f'{A}/results/analysis.json'))


def r(x, d):
    return round(float(x), d)


def p1(p):
    """A p-value to one significant figure (kept as a float so that '9 × 10⁻²⁸' can be traced)."""
    if p == 0:
        return 0.0
    e = math.floor(math.log10(p))
    return float(f'{round(p / 10 ** e)}e{e}') if p < 0.001 else r(p, 3)


def frac(h, n):
    return {'hits': h, 'n': n, 'pct': r(100 * h / n, 1)}


N = {}
N['ortholog_pairs'] = R['pairs']
er = R['equal_rate']
c = er['counts']
N['equal_rate'] = {k: frac(*c[k]) for k in ['mouse', 'rat', 'pooled', 'first2', 'randpair', 'nearpair']}
N['equal_rate']['fisher_pooled'] = {nm: {'OR': r(er['fisher'][f'pooled_vs_{nm}']['OR'], 2), 'p': r(er['fisher'][f'pooled_vs_{nm}']['p'], 2)}
                                    for nm in ['first2', 'randpair', 'nearpair']}
xp = er['xpaper']
N['equal_rate']['xpaper'] = dict(frac(xp['hits'], xp['eligible']), OR=r(xp['OR'], 1), p=p1(xp['p']))
hd = er['hit_direction']
N['hit_direction'] = {'human_preferring': hd['human_preferring'], 'n': hd['n'], 'base_rate_pct': r(100 * hd['base_rate_positive'], 1),
                      'p_one_sided': r(hd['p_one_sided'], 3)}
N['hit_targets'] = sorted({h[0].split('|')[0] for h in er['hits']})
rep = R['replication']
N['replication'] = {'species_rho': r(rep['species_signed']['rho'], 2), 'species_n': rep['species_signed']['n'],
                    'species_p': p1(rep['species_signed']['p']),
                    'null_rho': r(rep['null_first2_abs']['rho'], 2), 'null_n': rep['null_first2_abs']['n'],
                    'null_p': r(rep['null_first2_abs']['p'], 2)}
to = R['testing_order']
N['doc_level'] = {k: {'n': to[f'doc_{k}']['n'], 'median': r(to[f'doc_{k}']['median'], 2),
                      'fold': r(10 ** abs(to[f'doc_{k}']['median']), 2)} for k in ['human_major', 'rodent_major', 'equal']}
N['doc_level']['p'] = p1(to['doc_mw_p'])
N['doc_types'] = dict(to['doc_types'], total=sum(to['doc_types'].values()))
for key in ['pairdoc', 'pairdoc_mouse', 'pairdoc_rat', 'pairdoc_le2010', 'pairdoc_ge2011']:
    q = to[key]
    N[key] = {k: {'n': q[k]['n'], 'median': r(q[k]['median'], 3)} for k in ['human_major', 'rodent_major', 'equal']}
    N[key]['p'] = p1(q['mw_p'])
tm = R['target_medians']
N['target_medians'] = {k: {'n_docs': v['n_docs'], 'n_targets': v['n_targets'], 'median': r(v['median'], 2),
                           'pos': v['pos'], 'neg': v['neg'], 'sign_p': p1(v['sign_p'])} for k, v in tm.items()}
sel = R['selection']
N['selection'] = {k: {'n': v['n'], 'median': r(v['median'], 2), 'fold': r(10 ** v['median'], 1), 'pos': v['pos'], 'neg': v['neg'],
                      'pos_pct': r(100 * v['pos'] / v['n'], 1), 'sign_p': p1(v['sign_p']),
                      'per_paper': {'n': v['per_paper']['n'], 'pos': v['per_paper']['pos'], 'neg': v['per_paper']['neg'],
                                    'sign_p': p1(v['per_paper']['sign_p'])}} for k, v in sel.items()}
ht = er['hit_direction_by_human_target']
N['hit_direction_by_human_target'] = {'human_preferring': ht['human_preferring'], 'n': ht['n'],
                                      'p_one_sided': r(ht['p_one_sided'], 3)}
cz = R['censored']
N['censored'] = {'untested_with_censored': cz['untested_with_censored'], 'untested_total': cz['untested_total'],
                 'untested_with_censored_pct': r(100 * cz['untested_with_censored'] / cz['untested_total'], 1),
                 'selection': {k: {'n': cz[f'selection_{k}']['n'], 'median': r(cz[f'selection_{k}']['median'], 2),
                                   'pos': cz[f'selection_{k}']['pos'], 'neg': cz[f'selection_{k}']['neg'],
                                   'sign_p': p1(cz[f'selection_{k}']['sign_p'])} for k in ['human_major', 'rodent_major']},
                 'doc_level': {k: {'n': cz[f'doc_{k}']['n'], 'median': r(cz[f'doc_{k}']['median'], 2)}
                               for k in ['human_major', 'rodent_major', 'equal']},
                 'doc_p': p1(cz['doc_mw_p'])}
json.dump(N, open(f'{A}/numbers.json', 'w'), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
