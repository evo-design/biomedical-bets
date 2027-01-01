"""HumanIslets bulk export: IAPP relative to INS against donor age, in islet RNA-seq and islet proteomics.

Input: $BB_DATA/iapp-insulin-aging/humanislets/humanislets_bulk_export.zip (portal export of the donor, isolation,
cell_pro, gsis, proc_prot, and proc_rnaseq tables, with the unprocessed RNA-seq counts and protein intensities).
Donors kept for RNA are those retained in the processed RNA-seq table. log2 ratios use raw counts + 0.5. Estimates:
partial Spearman correlations with age (ranks residualized on type 2 diabetes, BMI, sex, isolation year, purity, and
cold ischemia time), with percentile bootstrap 95% intervals (seeded), and OLS slopes per decade with HC3 intervals.
Isolation year is a linear term except where stated (CATYEAR rows use one indicator per year). The 2019 isolations are
examined separately. The main analysis runs with 5,000 bootstrap draws; the follow-up on
the four-gene beta-cell panel reruns the main analysis with 1,000 draws and continues the same random stream.
Writes results/humanislets_main.tsv and results/humanislets_followup.tsv (aggregate estimates only, no donor rows),
and results/humanislets_by_year.tsv (number of RNA donors and age quartiles per isolation year; years with fewer than
5 donors show counts only).
"""
import os
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.regression.linear_model import OLS
from statsmodels.tools.tools import add_constant
from scipy.stats import mannwhitneyu, norm, rankdata, spearmanr

A = Path(__file__).resolve().parent
RES = A / "results"
RES.mkdir(exist_ok=True)
ZIP = Path(os.environ.get("BB_DATA", "data")) / "iapp-insulin-aging" / "humanislets" / "humanislets_bulk_export.zip"
SEED = 20261226


def main_analysis(NB):
    rng = np.random.default_rng(SEED)
    rows = []
    z = zipfile.ZipFile(ZIP)
    def get(name, **kw):
        f = next(n for n in z.namelist() if n.endswith('/' + name + '.csv'))
        return pd.read_csv(z.open(f), index_col=0, keep_default_na=False, na_values=['NA', ''], **kw)

    donor = get('donor'); iso = get('isolation'); cellp = get('cell_pro')
    d = donor.join(iso, rsuffix='_iso').join(cellp)
    d['year'] = pd.to_numeric(d.isolationdate.astype(str).str[:4], errors='coerce')
    d['age'] = d.donorage.astype(float)
    d['sex'] = d.donorsex.map({'Male': 0., 'Female': 1.})
    d['T2'] = pd.to_numeric(d.T2_diabetes, errors='coerce')
    d['BMI'] = d.bodymassindex.astype(float)
    d['purity'] = d.puritypercentage.astype(float)
    d['cold'] = d.coldischemiatime.astype(float)

    raw = get('unproc_rnaseq').T  # donors x Entrez
    raw.columns = raw.columns.astype(str)
    proc = get('proc_rnaseq')
    retained = [c for c in raw.index if c in set(proc.columns)]
    excl = raw.loc[~raw.index.isin(retained)]
    raw = raw.loc[retained]
    lib = raw.sum(axis=1)
    G = {'IAPP': '3375', 'INS': '3630', 'PCSK1': '5122', 'G6PC2': '57818', 'SLC30A8': '169026',
         'ABCC8': '6833', 'CDKN2A': '1029'}
    for g, e in G.items():
        d.loc[raw.index, 'cnt_' + g] = raw[e]
        d.loc[raw.index, 'cpm_' + g] = np.log2((raw[e] + .5) / lib * 1e6)
    d['rna'] = np.log2((d.cnt_IAPP + .5) / (d.cnt_INS + .5))
    d['rna_pcsk1'] = np.log2((d.cnt_IAPP + .5) / (d.cnt_PCSK1 + .5))
    for g in ['PCSK1', 'G6PC2', 'SLC30A8', 'ABCC8']:
        d['ctl_' + g] = np.log2((d['cnt_' + g] + .5) / (d.cnt_INS + .5))
    d.loc[raw.index, 'logdepth'] = np.log10(lib)
    d.loc[raw.index, 'ngenes'] = (raw > 0).sum(axis=1)

    up = get('unproc_prot').T
    d['prot'] = np.log2(up['P10997'] / up['P01308'])
    d['p_IAPP'] = np.log2(up['P10997']); d['p_INS'] = np.log2(up['P01308'])

    inputs = dict(n_rna_raw_cols=len(retained) + len(excl), n_rna_retained=len(retained), n_rna_excluded=len(excl),
                  excluded_max_IAPP=float(excl['3375'].max()) if len(excl) else np.nan,
                  excluded_max_INS=float(excl['3630'].max()) if len(excl) else np.nan,
                  retained_min_IAPP=float(raw['3375'].min()), retained_min_INS=float(raw['3630'].min()),
                  n_prot_cols=up.shape[0], n_prot_IAPP_measured=int(up['P10997'].notna().sum()),
                  n_prot_INS_measured=int(up['P01308'].notna().sum()),
                  n_paired=int(d[['rna', 'prot']].dropna().shape[0]))
    print(inputs)

    BASE = ['T2', 'BMI', 'sex', 'year', 'purity', 'cold']

    def _pr(V):
        """V: (B, n, 2+k) with cols [x, y, covs...]; rank x,y within each draw, residualize on [1,covs]."""
        R = rankdata(V[:, :, :2], axis=1)
        Q = np.concatenate([np.ones(V.shape[:2] + (1,)), V[:, :, 2:]], axis=2)
        R = R - Q @ (np.linalg.pinv(Q) @ R)
        num = (R[:, :, 0] * R[:, :, 1]).sum(1)
        den = np.sqrt((R[:, :, 0] ** 2).sum(1) * (R[:, :, 1] ** 2).sum(1))
        return num / den

    def prcorr(df, y, covs, x='age', nb=NB, paired_with=None):
        cols = [x, y] + ([paired_with] if paired_with else []) + covs
        w = df[cols].dropna()
        V = w.to_numpy(float)
        def calc(Vb):
            if paired_with:
                a = _pr(Vb[:, :, [0, 1] + list(range(3, Vb.shape[2]))])
                b = _pr(Vb[:, :, [0, 2] + list(range(3, Vb.shape[2]))])
                return np.stack([a, b, a - b], 1)
            return _pr(Vb)[:, None]
        obs = calc(V[None])[0]
        draws = np.concatenate([calc(V[rng.integers(len(V), size=(500, len(V)))]) for _ in range(nb // 500)])
        lo, hi = np.nanquantile(draws, [.025, .975], axis=0)
        return len(w), obs, lo, hi

    rows = []
    def rec(label, n, est, lo, hi, note=''):
        rows.append(dict(analysis=label, n=n, estimate=round(float(est), 4), lo=round(float(lo), 4), hi=round(float(hi), 4), note=note))
        print(f'{label:60s} n={n:4d} est={est:+.4f} [{lo:+.4f}, {hi:+.4f}] {note}')

    # 1. Headline reproduction
    n, o, lo, hi = prcorr(d, 'rna', BASE); rec('RNA IAPP/INS vs age, all RNA donors', n, o[0], lo[0], hi[0])
    n, o, lo, hi = prcorr(d[d.age >= 18], 'rna', BASE); rec('RNA IAPP/INS vs age, adults', n, o[0], lo[0], hi[0])
    n, o, lo, hi = prcorr(d, 'rna', BASE + ['beta_end', 'exo_per']); rec('RNA IAPP/INS vs age, + beta/exocrine fractions', n, o[0], lo[0], hi[0])
    for g in ['IAPP', 'INS']:
        n, o, lo, hi = prcorr(d, 'cpm_' + g, BASE); rec(f'RNA {g} log2CPM vs age', n, o[0], lo[0], hi[0])
    n, o, lo, hi = prcorr(d, 'rna', BASE, paired_with='prot', nb=max(NB, 10000))
    rec('PAIRED RNA IAPP/INS vs age', n, o[0], lo[0], hi[0])
    rec('PAIRED protein IAPP/INS vs age', n, o[1], lo[1], hi[1])
    rec('PAIRED RNA minus protein', n, o[2], lo[2], hi[2])
    nd = d[d.T2 == 0]
    n, o, lo, hi = prcorr(nd, 'rna', [c for c in BASE if c != 'T2'], paired_with='prot')
    rec('PAIRED no T2D: RNA', n, o[0], lo[0], hi[0]); rec('PAIRED no T2D: protein', n, o[1], lo[1], hi[1]); rec('PAIRED no T2D: RNA minus protein', n, o[2], lo[2], hi[2])

    # 2. Year split
    yrs = d.loc[d.rna.notna() & d[BASE].notna().all(1)]
    cov_noyear = [c for c in BASE if c != 'year']
    pairedset = d.dropna(subset=['rna', 'prot'])
    for lab, df in [('paired', pairedset), ('allRNA', d.dropna(subset=['rna']))]:
        for spec, m, covs in [('2019', df.year == 2019, cov_noyear), ('other', df.year != 2019, BASE)]:
            sub = df[m]
            n, o, lo, hi = prcorr(sub, 'rna', covs); rec(f'YEAR {lab} {spec}: RNA', n, o[0], lo[0], hi[0],
                                                          f'age IQR {sub.age.quantile(.25):.0f}-{sub.age.quantile(.75):.0f}')
            if lab == 'paired':
                n, o, lo, hi = prcorr(sub, 'prot', covs); rec(f'YEAR {lab} {spec}: protein', n, o[0], lo[0], hi[0])
                n, o, lo, hi = prcorr(sub, 'rna', covs, paired_with='prot'); rec(f'YEAR {lab} {spec}: RNA minus protein', n, o[2], lo[2], hi[2])
    # categorical year
    dd = pd.get_dummies(d.year, prefix='Y', dtype=float)
    d2 = pd.concat([d, dd], axis=1)
    pset = d2.dropna(subset=['rna', 'prot'] + BASE)
    ycols = [c for c in dd.columns if pset[c].sum() > 0][1:]
    n, o, lo, hi = prcorr(pset, 'rna', cov_noyear + ycols, paired_with='prot', nb=max(NB, 10000))
    rec('CATYEAR paired RNA', n, o[0], lo[0], hi[0]); rec('CATYEAR paired protein', n, o[1], lo[1], hi[1]); rec('CATYEAR paired RNA minus protein', n, o[2], lo[2], hi[2])
    rset = d2.dropna(subset=['rna'] + BASE)
    ycols_r = [c for c in dd.columns if rset[c].sum() > 0][1:]
    n, o, lo, hi = prcorr(rset, 'rna', cov_noyear + ycols_r); rec('CATYEAR all RNA donors: RNA', n, o[0], lo[0], hi[0])

    # leave one year out, all RNA donors
    for yv in sorted(rset.year.dropna().unique()):
        sub = rset[rset.year != yv]
        if (rset.year == yv).sum() < 3: continue
        n, o, lo, hi = prcorr(sub, 'rna', BASE, nb=1000); rec(f'LOYO allRNA omit {int(yv)} (n_year={int((rset.year==yv).sum())})', n, o[0], lo[0], hi[0])

    # 3. Interaction / heterogeneity
    w = rset.copy()
    w['y19'] = (w.year == 2019).astype(float)
    w['ra'] = rankdata(w.age); w['rr'] = rankdata(w.rna)
    w['ra_c'] = (w.ra - w.ra.mean()) / w.ra.std()
    X = add_constant(pd.concat([w[['ra_c', 'y19']], (w.ra_c * w.y19).rename('int'), w[cov_noyear + ['year']]], axis=1))
    fit = OLS((w.rr - w.rr.mean()) / w.rr.std(), X).fit(cov_type='HC3')
    rec('INTERACT rank age x 2019 (allRNA), coef', len(w), fit.params['int'], *fit.conf_int().loc['int'], f'P={fit.pvalues["int"]:.3g}')
    # raw-scale slope interaction
    w['age10'] = w.age / 10
    X = add_constant(pd.concat([w[['age10', 'y19']], (w.age10 * w.y19).rename('int'), w[cov_noyear + ['year']]], axis=1))
    fit = OLS(w.rna, X).fit(cov_type='HC3')
    rec('INTERACT log2 per decade age x 2019 (allRNA), coef', len(w), fit.params['int'], *fit.conf_int().loc['int'], f'P={fit.pvalues["int"]:.3g}')
    # Fisher z of subgroup partial correlations
    r19 = [r for r in rows if r['analysis'] == 'YEAR allRNA 2019: RNA'][0]
    rot = [r for r in rows if r['analysis'] == 'YEAR allRNA other: RNA'][0]
    z1, z2 = np.arctanh(r19['estimate']), np.arctanh(rot['estimate'])
    se = np.sqrt(1 / (r19['n'] - 3 - len(cov_noyear)) + 1 / (rot['n'] - 3 - len(BASE)))
    zz = (z1 - z2) / se
    rec('FISHERZ 2019 vs other partial r difference (z)', r19['n'] + rot['n'], zz, np.nan, np.nan, f'two-sided P={2*norm.sf(abs(zz)):.3g}')

    # 4. Slopes per decade (OLS HC3)
    def slope(df, y, covs):
        w = df[[y, 'age'] + covs].dropna()
        X = add_constant(pd.concat([w.age / 10, w[covs]], axis=1))
        f = OLS(w[y], X).fit(cov_type='HC3')
        return len(w), f.params['age'], *f.conf_int().loc['age'], f.pvalues['age']
    for lab, df, covs in [('all RNA', d, BASE), ('adults', d[d.age >= 18], BASE), ('2019', d[d.year == 2019], cov_noyear),
                          ('non-2019', d[d.year != 2019], BASE), ('no T2D', d[d.T2 == 0], [c for c in BASE if c != 'T2'])]:
        n, b, lo, hi, p = slope(df, 'rna', covs); rec(f'SLOPE log2 IAPP/INS per decade, {lab}', n, b, lo, hi, f'P={p:.3g}')
    n, b, lo, hi, p = slope(pairedset, 'prot', BASE); rec('SLOPE log2 protein IAPP/INS per decade, paired', n, b, lo, hi, f'P={p:.3g}')
    n, b, lo, hi, p = slope(pairedset, 'rna', BASE); rec('SLOPE log2 RNA IAPP/INS per decade, paired', n, b, lo, hi, f'P={p:.3g}')

    # 5. Positive control and selectivity controls
    for lab, df, covs in [('all', d, BASE), ('2019', d[d.year == 2019], cov_noyear), ('non-2019', d[d.year != 2019], BASE)]:
        n, o, lo, hi = prcorr(df, 'cpm_CDKN2A', covs, nb=2000); rec(f'POSCTRL CDKN2A log2CPM vs age, {lab}', n, o[0], lo[0], hi[0])
    for g in ['PCSK1', 'G6PC2', 'SLC30A8', 'ABCC8']:
        n, o, lo, hi = prcorr(d, 'ctl_' + g, BASE, nb=2000); rec(f'CONTROL {g}/INS RNA vs age', n, o[0], lo[0], hi[0])
        n, b, lo, hi, p = slope(d, 'ctl_' + g, BASE); rec(f'CONTROL SLOPE {g}/INS per decade', n, b, lo, hi, f'P={p:.3g}')
    n, o, lo, hi = prcorr(d, 'rna_pcsk1', BASE, nb=2000); rec('RNA IAPP/PCSK1 vs age', n, o[0], lo[0], hi[0])
    for lab, df, covs in [('2019', d[d.year == 2019], cov_noyear), ('non-2019', d[d.year != 2019], BASE)]:
        n, o, lo, hi = prcorr(df, 'rna_pcsk1', covs, nb=2000); rec(f'RNA IAPP/PCSK1 vs age, {lab}', n, o[0], lo[0], hi[0])

    # 6. Protein assay checks
    p = d.dropna(subset=['rna', 'prot'])
    r, pv = spearmanr(p.rna, p.prot); rec('ASSAY Spearman RNA ratio vs protein ratio (paired, unadjusted)', len(p), r, np.nan, np.nan, f'P={pv:.3g}')
    r, pv = spearmanr(p.cpm_IAPP, p.p_IAPP); rec('ASSAY Spearman IAPP RNA (log2CPM) vs IAPP protein', len(p), r, np.nan, np.nan, f'P={pv:.3g}')
    r, pv = spearmanr(p.cpm_INS, p.p_INS); rec('ASSAY Spearman INS RNA (log2CPM) vs INS protein', len(p), r, np.nan, np.nan, f'P={pv:.3g}')
    covT = ['age', 'BMI', 'sex', 'year', 'purity', 'cold']
    n, o, lo, hi = prcorr(d, 'rna', covT, x='T2', paired_with='prot', nb=3000)
    rec('ASSAY T2D vs RNA ratio (paired)', n, o[0], lo[0], hi[0]); rec('ASSAY T2D vs protein ratio (paired)', n, o[1], lo[1], hi[1])
    # missingness of IAPP protein by age
    pp = d.loc[up.index]
    miss = up['P10997'].isna()
    if miss.any():
        rec('ASSAY IAPP protein missing, n', len(up), miss.sum(), np.nan, np.nan, f'median age missing {pp.age[miss].median():.0f} vs measured {pp.age[~miss].median():.0f}')
    else:
        rec('ASSAY IAPP protein missing, n', len(up), 0, np.nan, np.nan, 'none missing')

    # 7. 2019 batch signature
    rr = d.dropna(subset=['rna'])
    for v in ['logdepth', 'ngenes', 'rna', 'age', 'purity', 'cold']:
        a, b = rr.loc[rr.year == 2019, v].dropna(), rr.loc[rr.year != 2019, v].dropna()
        u = mannwhitneyu(a, b)
        rec(f'BATCH {v}: median 2019 minus median other', len(a) + len(b), a.median() - b.median(), np.nan, np.nan,
            f'2019 median {a.median():.3g}, other {b.median():.3g}, MWU P={u.pvalue:.3g}')
    # common age window
    for lab, df, covs in [('2019 ages 30-70', rr[(rr.year == 2019) & rr.age.between(30, 70)], cov_noyear),
                          ('non-2019 ages 30-70', rr[(rr.year != 2019) & rr.age.between(30, 70)], BASE),
                          ('non-2019 ages 18-60', rr[(rr.year != 2019) & rr.age.between(18, 60)], BASE)]:
        n, o, lo, hi = prcorr(df, 'rna', covs, nb=2000); rec(f'AGEWINDOW RNA, {lab}', n, o[0], lo[0], hi[0])
    # donors per year (aggregate)
    cnt = rr.groupby('year').agg(n=('age', 'size'), age_q1=('age', lambda s: s.quantile(.25)), age_med=('age', 'median'), age_q3=('age', lambda s: s.quantile(.75)))
    cnt.loc[cnt.n < 5, ['age_q1', 'age_med', 'age_q3']] = np.nan  # suppress small cells
    print(cnt)


    return dict(d=d, prcorr=prcorr, BASE=BASE, rows=rows, cnt=cnt, inputs=inputs)


def followup(g):
    d, prcorr, BASE = g["d"], g["prcorr"], g["BASE"]
    rows = []
    cov_noyear = [c for c in BASE if c != 'year']

    def rec(label, n, est, lo=np.nan, hi=np.nan, note=''):
        rows.append(dict(analysis=label, n=n, estimate=round(float(est), 4), lo=round(float(lo), 4), hi=round(float(hi), 4), note=note))
        print(f'{label:62s} n={n:4d} est={est:+.4f} [{lo:+.4f}, {hi:+.4f}] {note}')
    ctl = ['PCSK1', 'G6PC2', 'SLC30A8', 'ABCC8']
    d['iapp_vs_panel'] = np.log2(d.cnt_IAPP + .5) - np.mean([np.log2(d['cnt_' + c] + .5) for c in ctl], axis=0)
    d['ins_vs_panel'] = np.log2(d.cnt_INS + .5) - np.mean([np.log2(d['cnt_' + c] + .5) for c in ctl], axis=0)
    subsets = [('all', d, BASE), ('2019', d[d.year == 2019], cov_noyear), ('non-2019', d[d.year != 2019], BASE)]
    for y in ['iapp_vs_panel', 'ins_vs_panel'] + ['ctl_' + c for c in ctl]:
        for lab, df, covs in subsets:
            n, o, lo, hi = prcorr(df, y, covs, nb=2000); rec(f'{y} vs age, {lab}', n, o[0], lo[0], hi[0])
    def slope(df, y, covs):
        w = df[[y, 'age'] + covs].dropna(); X = add_constant(pd.concat([w.age / 10, w[covs]], axis=1))
        f = OLS(w[y], X).fit(cov_type='HC3'); return len(w), f.params['age'], *f.conf_int().loc['age'], f.pvalues['age']
    for lab, df, covs in subsets:
        n, b, lo, hi, p = slope(df, 'iapp_vs_panel', covs); rec(f'SLOPE IAPP vs control panel per decade, {lab}', n, b, lo, hi, f'P={p:.3g}')
    rr = d.dropna(subset=['rna'])
    for v in ['cpm_IAPP', 'cpm_INS', 'cpm_PCSK1', 'cpm_G6PC2', 'cpm_SLC30A8', 'cpm_ABCC8', 'iapp_vs_panel', 'ins_vs_panel'] + ['ctl_' + c for c in ctl]:
        a, b = rr.loc[rr.year == 2019, v].dropna(), rr.loc[rr.year != 2019, v].dropna()
        rec(f'LEVEL {v}: median 2019 minus other', len(a) + len(b), a.median() - b.median(), note=f'MWU P={mannwhitneyu(a, b).pvalue:.3g}')
    # variance of IAPP/INS in 2019 vs other
    a, b = rr.loc[rr.year == 2019, 'rna'], rr.loc[rr.year != 2019, 'rna']
    rec('SPREAD SD of log2 IAPP/INS, 2019 / other', len(rr), a.std() / b.std(), note=f'2019 SD {a.std():.2f}, other SD {b.std():.2f}')
    # isolation year as a category (one indicator per year) instead of a linear term; run last, so the bootstrap
    # draws of every earlier estimate are unchanged
    dd = pd.get_dummies(d.year, prefix='Y', dtype=float)
    d2 = pd.concat([d, dd], axis=1)
    for y in ['rna', 'iapp_vs_panel']:
        w = d2.dropna(subset=[y, 'age'] + BASE)
        yc = [c for c in dd.columns if w[c].sum() > 0][1:]
        n, b, lo, hi, p = slope(w, y, cov_noyear + yc); rec(f'CATYEAR SLOPE {y} per decade, all', n, b, lo, hi, f'P={p:.3g}')
        n, o, lo, hi = prcorr(w, y, cov_noyear + yc, nb=2000); rec(f'CATYEAR {y} vs age, all', n, o[0], lo[0], hi[0])

    return rows


if __name__ == "__main__":
    g = main_analysis(5000)
    pd.DataFrame(g["rows"]).to_csv(RES / "humanislets_main.tsv", sep="\t", index=False)
    g["cnt"].to_csv(RES / "humanislets_by_year.tsv", sep="\t")
    pd.Series(g["inputs"]).to_csv(RES / "humanislets_inputs.tsv", sep="\t", header=False)
    g1 = main_analysis(1000)
    pd.DataFrame(followup(g1)).to_csv(RES / "humanislets_followup.tsv", sep="\t", index=False)
