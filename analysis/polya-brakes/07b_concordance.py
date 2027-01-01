#!/usr/bin/env python3
"""Does GTEx (post-mortem, poly(A)-selected) overstate ALE usage relative to living tissue?

For census events passing F4 and, as a control, entry junctions into GENCODE poison exons in the same genes,
compare pooled usage in a GTEx tissue with pooled usage in the matching living cohort from 07_living_tissue.py:
  Heart - Left Ventricle  vs heart_surgical
  Brain - Cortex          vs brain_surgical
Usage = entry / (entry + canonical intron junction); both sides need >= 50 reads.
A poly(A)-proximal 3' bias would inflate an ALE entry junction (a few hundred nt from the tail of the short
isoform) relative to the canonical junction (far from the tail of the long mRNA) and would scale with the
3'-distance of the canonical junction. Poison-exon entries sit next to the canonical junction in both
isoforms, so they serve as the comparator.
Output: results/concordance.tsv, results/numbers_07b.json
"""
import gzip, json
import numpy as np, pandas as pd
from scipy import stats
from common import *

PAIRS = [("Heart - Left Ventricle", "heart_surgical"), ("Brain - Cortex", "brain_surgical")]
coh = json.load(open(RES / "living_cohorts.json"))
filt = pd.read_csv(RES / "junction_candidates_filtered.tsv", sep="\t")
allc = pd.read_csv(RES / "junction_candidates.tsv", sep="\t")
ale = filt[filt.F4 & ~filt.gencode_PE_acceptor].copy(); ale["set"] = "ALE"   # disjoint from the poison-exon set
genes = set(ale.gene)
pe = allc[allc.gencode_PE_acceptor & allc.gene.isin(genes)].copy(); pe["set"] = "PE"
ev = pd.concat([ale, pe], ignore_index=True)
tp = pd.read_csv(BIG / "tissue_psi.tsv", sep="\t")
tp = tp[tp.tissue.isin([p[0] for p in PAIRS])].set_index(["event", "tissue"])
models = load_models()


def downstream_len(gname, intron_k):
    """Exonic length of the canonical transcript 3' of intron k (exons k+1..end), i.e. distance of the
    canonical junction from the poly(A) tail of the full-length mRNA."""
    _, t = canonical(models[gname])
    ex = t["exons"]  # 5'->3' order
    return int(sum(e - s + 1 for s, e in ex[intron_k:]))


rows = []
cache = {}
for r in ev.itertuples():
    for gt, lc in PAIRS:
        key = (r.gene, lc)
        if key not in cache:
            cache[key] = {(j["start"], j["end"]): j["samples"] for j in
                          parse_snaptron(gzip.open(SNAP / "srav3h_living" / f"{r.gene}.{lc}.tsv.gz", "rt").read())}
        jm = cache[key]
        rails = {x for v in coh[lc].values() for x in v}
        a = sum(jm.get((r.junc_start, r.junc_end), {}).get(x, 0) for x in rails)
        b = sum(jm.get((r.can_s, r.can_e), {}).get(x, 0) for x in rails)
        if (r.event, gt) not in tp.index:
            continue
        g = tp.loc[(r.event, gt)]
        if g.denom < 50 or a + b < 50:
            continue
        ale_len = abs(r.pas_pos - r.acceptor_X) + 1 if r.set == "ALE" and pd.notna(r.pas_pos) else np.nan
        rows.append({"event": r.event, "gene": r.gene, "set": r.set, "pair": lc, "gtex_psi": g.psi, "gtex_denom": int(g.denom),
                     "living_psi": a / (a + b), "living_denom": a + b, "downstream_len": downstream_len(r.gene, r.intron_k),
                     "ale_len": ale_len})
d = pd.DataFrame(rows)
if d.empty:
    raise SystemExit("no comparable events")
d["log2_ratio"] = np.log2((d.gtex_psi + 0.01) / (d.living_psi + 0.01))
d.to_csv(RES / "concordance.tsv", sep="\t", index=False)

num = {}
for lc in ["heart_surgical", "brain_surgical"]:
    for s in ["ALE", "PE"]:
        x = d[(d.pair == lc) & (d.set == s)]
        tag = f"conc_{lc}_{s}"
        num[f"{tag}_n"] = int(len(x))
        if len(x) < 3:
            continue
        rho, p = stats.spearmanr(x.gtex_psi, x.living_psi)
        num[f"{tag}_rho"] = float(rho); num[f"{tag}_rho_p"] = float(p)
        num[f"{tag}_median_log2_ratio"] = float(x.log2_ratio.median())
        num[f"{tag}_frac_living_ge_half"] = float((x.living_psi >= 0.5 * x.gtex_psi).mean())
        num[f"{tag}_median_gtex"] = float(x.gtex_psi.median()); num[f"{tag}_median_living"] = float(x.living_psi.median())
    a_, p_ = d[(d.pair == lc) & (d.set == "ALE")].log2_ratio, d[(d.pair == lc) & (d.set == "PE")].log2_ratio
    if len(a_) >= 3 and len(p_) >= 3:
        num[f"conc_{lc}_ALE_vs_PE_mwu_p"] = float(stats.mannwhitneyu(a_, p_).pvalue)
# Robustness of the ALE-PE contrast in each pair:
#  - gene level: median log2 ratio per gene, paired within genes that have both kinds (two-sided Wilcoxon), so that
#    genes with several events are not counted several times;
#  - symmetric selection: both kinds restricted to events whose mean usage over GTEx and living tissue is at least 1%,
#    so that neither kind is selected on its GTEx value alone (the ALE set is selected on GTEx usage through F4).
for lc in ["heart_surgical", "brain_surgical"]:
    sub = d[d.pair == lc]
    ga = sub[sub.set == "ALE"].groupby("gene").log2_ratio.median()
    gp = sub[sub.set == "PE"].groupby("gene").log2_ratio.median()
    both = sorted(set(ga.index) & set(gp.index))
    t = f"conc_{lc}_genepaired"
    num[f"{t}_n_genes"] = len(both)
    if len(both) >= 10:
        num[f"{t}_ALE_median_log2_ratio"] = float(ga[both].median())
        num[f"{t}_PE_median_log2_ratio"] = float(gp[both].median())
        num[f"{t}_frac_ALE_higher"] = float((ga[both] > gp[both]).mean())
        num[f"{t}_wilcoxon_p"] = float(stats.wilcoxon(ga[both], gp[both]).pvalue)
    m = sub[(sub.gtex_psi + sub.living_psi) / 2 >= 0.01]
    a_, p_ = m[m.set == "ALE"].log2_ratio, m[m.set == "PE"].log2_ratio
    t = f"conc_{lc}_mean1pct"
    num[f"{t}_ALE_n"], num[f"{t}_PE_n"] = int(len(a_)), int(len(p_))
    if len(a_) >= 3 and len(p_) >= 3:
        num[f"{t}_ALE_median_log2_ratio"] = float(a_.median())
        num[f"{t}_PE_median_log2_ratio"] = float(p_.median())
        num[f"{t}_mwu_p"] = float(stats.mannwhitneyu(a_, p_).pvalue)
x = d[d.set == "ALE"]
rho, p = stats.spearmanr(np.log10(x.downstream_len), x.log2_ratio)
num["conc_ALE_ratio_vs_downstream_rho"] = float(rho); num["conc_ALE_ratio_vs_downstream_p"] = float(p)
num["conc_ALE_ratio_vs_downstream_n"] = int(len(x))
# The pooled test above counts events measured in both pairs twice; the per-pair tests below have one row per event.
for lc in ["heart_surgical", "brain_surgical"]:
    xx = x[x.pair == lc]
    rho, p = stats.spearmanr(np.log10(xx.downstream_len), xx.log2_ratio)
    num[f"conc_{lc}_ALE_ratio_vs_downstream_rho"] = float(rho)
    num[f"conc_{lc}_ALE_ratio_vs_downstream_p"] = float(p)
    num[f"conc_{lc}_ALE_ratio_vs_downstream_n"] = int(len(xx))
num["conc_ALE_events_distinct"] = int(x.event.nunique())
num["conc_ALE_set_events"] = int(len(ale))                         # F4 events outside annotated poison-exon acceptors
num["conc_ALE_set_removed_pe_acceptor"] = int(filt.F4.sum() - len(ale))
for e in ["NIPBL_i11_36996472", "PKP2_i1_32894778"]:
    for r in d[d.event == e].itertuples():
        num[f"conc_{e.split('_')[0]}_{r.pair}_gtex"] = float(r.gtex_psi)
        num[f"conc_{e.split('_')[0]}_{r.pair}_living"] = float(r.living_psi)
        num[f"conc_{e.split('_')[0]}_downstream_len"] = int(r.downstream_len)
json.dump(num, open(RES / "numbers_07b.json", "w"), indent=1)
for k, v in num.items():
    print(k, v)
