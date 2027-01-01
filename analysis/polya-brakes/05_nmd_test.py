#!/usr/bin/env python3
"""NMD sensitivity of one-sided ALE entry junctions versus annotated poison-exon inclusion junctions.

Both event classes are measured the same way: a junction from the canonical donor of intron k to an acceptor inside the
intron (ALE start or poison-exon start) against the canonical junction of intron k. In each paired NMD-inhibition design
(nmd_design.json; Snaptron srav3h) usage = (inc + 0.5) / (inc + can + 1) with reads pooled across replicates per arm;
an event is measurable in a design if inc + can >= 20 in both arms. Per event: median log2(usage_kd / usage_ctrl) over
measurable designs. Classes compared with a two-sided Mann-Whitney U test.
Input: results/junction_candidates_filtered.tsv (from 06), results/gencode_poison_exons.tsv.
Output: results/nmd_events.tsv, results/nmd_per_design.tsv
"""
import gzip, json
import numpy as np, pandas as pd
from scipy import stats
from common import *

design = {k: v for k, v in json.load(open(HERE / "nmd_design.json")).items() if not k.startswith("_")}
cand = pd.read_csv(RES / "junction_candidates.tsv", sep="\t")
pe = pd.read_csv(RES / "gencode_poison_exons.tsv", sep="\t")

# ALE test set: one-sided entry junctions with a canonical acceptor and PAS support (tissue usage not required here)
cand = pd.read_csv(RES / "junction_candidates_filtered.tsv", sep="\t")
# one-sided, PAS-supported, canonical acceptor, not Alu (usage not required), and not an annotated poison-exon acceptor,
# so that the two classes compared below share no junction
ale = cand[cand.F3 & ~cand.alu_acceptor & ~cand.gencode_PE_acceptor].copy()
ale["cls"] = "ALE"
ev = [dict(event=r.event, gene=r.gene, cls="ALE", chrom=r.chrom, strand=r.strand, inc=(r.junc_start, r.junc_end),
           can=(r.can_s, r.can_e)) for r in ale.itertuples()]
for r in pe.itertuples():
    if r.strand == "+":
        inc = (r.can_s, r.pe_start - 1)
    else:
        inc = (r.pe_end + 1, r.can_e)
    ev.append(dict(event=f"{r.gene}_PE_i{r.intron_k}_{r.pe_start}", gene=r.gene, cls="PE", chrom=r.chrom, strand=r.strand,
                   inc=inc, can=(r.can_s, r.can_e)))

cache = {}


def junc_map(gene):
    if gene not in cache:
        f = SNAP / "srav3h_nmd" / f"{gene}.tsv.gz"
        if not f.exists():
            print(f"WARNING: missing srav3h_nmd file for {gene}", flush=True)
            cache[gene] = {}
        else:
            cache[gene] = {(j["start"], j["end"]): j["samples"] for j in parse_snaptron(gzip.open(f, "rt").read())}
    return cache[gene]


rows = []
for e in ev:
    jm = junc_map(e["gene"])
    inc_s, can_s = jm.get(e["inc"], {}), jm.get(e["can"], {})
    for dname, d in design.items():
        ik = sum(inc_s.get(x, 0) for x in d["kd"]); ck = sum(can_s.get(x, 0) for x in d["kd"])
        ic = sum(inc_s.get(x, 0) for x in d["ctrl"]); cc = sum(can_s.get(x, 0) for x in d["ctrl"])
        if ik + ck >= 20 and ic + cc >= 20:
            uk, uc = (ik + 0.5) / (ik + ck + 1), (ic + 0.5) / (ic + cc + 1)
            rows.append({"event": e["event"], "gene": e["gene"], "cls": e["cls"], "design": dname, "inc_kd": ik, "can_kd": ck,
                         "inc_ctrl": ic, "can_ctrl": cc, "usage_kd": uk, "usage_ctrl": uc, "log2fc": np.log2(uk / uc)})
pdz = pd.DataFrame(rows)
pdz.to_csv(RES / "nmd_per_design.tsv", sep="\t", index=False)
# positive-control check: SR-protein poison exons (classic NMD substrates) must rise >= 2-fold for a design to count
SR = ["SRSF2", "SRSF3", "SRSF6", "SRSF7", "TRA2B"]
hi3 = pd.read_csv(RES / "hi3_genes.tsv", sep="\t")
HI3 = set(hi3.loc[hi3.canonical_protein_coding, "gene"])
ctrl = pdz[(pdz.cls == "PE") & pdz.gene.isin(SR)]
per_design = ctrl.groupby("design").log2fc.median()
good = sorted(per_design[per_design >= 1].index)
print("per-design median log2FC of SR-protein poison exons (positive controls):")
print(per_design.round(2).to_string())
print("designs passing the positive control:", good)


def summarise(sub, tag):
    agg = sub.groupby(["event", "gene", "cls"]).agg(n_designs=("design", "nunique"), median_log2fc=("log2fc", "median"),
                                                     usage_ctrl=("usage_ctrl", "median"), usage_kd=("usage_kd", "median")).reset_index()
    a, p = agg[agg.cls == "ALE"], agg[(agg.cls == "PE") & agg.gene.isin(HI3)]
    u = stats.mannwhitneyu(a.median_log2fc, p.median_log2fc, alternative="two-sided")
    out = {
        f"nmd_{tag}_designs": int(sub.design.nunique()),
        f"nmd_{tag}_runs": int(sum(len(design[d]["kd"]) + len(design[d]["ctrl"]) for d in sub.design.unique())),
        f"nmd_{tag}_ale_events": int(len(a)), f"nmd_{tag}_ale_genes": int(a.gene.nunique()),
        f"nmd_{tag}_pe_events": int(len(p)), f"nmd_{tag}_pe_genes": int(p.gene.nunique()),
        f"nmd_{tag}_ale_median_fold": round(float(2 ** a.median_log2fc.median()), 2),
        f"nmd_{tag}_pe_median_fold": round(float(2 ** p.median_log2fc.median()), 2),
        f"nmd_{tag}_ale_frac_up2x": round(float((a.median_log2fc >= 1).mean()), 3),
        f"nmd_{tag}_pe_frac_up2x": round(float((p.median_log2fc >= 1).mean()), 3),
        f"nmd_{tag}_ale_frac_up1p5x": round(float((a.median_log2fc >= np.log2(1.5)).mean()), 3),
        f"nmd_{tag}_pe_frac_up1p5x": round(float((p.median_log2fc >= np.log2(1.5)).mean()), 3),
        f"nmd_{tag}_mwu_p": float(u.pvalue),
    }
    return agg, out


agg_all, n_all = summarise(pdz, "all")
agg, n_good = summarise(pdz[pdz.design.isin(good)], "pc")
agg.to_csv(RES / "nmd_events.tsv", sep="\t", index=False)
num = {"nmd_designs_total": len(design), "nmd_runs_total": int(sum(len(d["kd"]) + len(d["ctrl"]) for d in design.values())),
       "nmd_designs_pass_pc": len(good), **{f"nmd_sr_pe_log2fc_{d}": round(float(v), 2) for d, v in per_design.items()},
       **n_good, **n_all}
sr = agg[agg.gene.isin(SR)]
num["nmd_pc_sr_pe_events"] = int(len(sr))
num["nmd_ale_removed_pe_acceptor"] = int((cand.F3 & ~cand.alu_acceptor & cand.gencode_PE_acceptor).sum())
num["nmd_pc_sr_pe_median_fold"] = round(float(2 ** sr.median_log2fc.median()), 2)

# Sensitivity: coverage. Only design-level measurements with >= 100 reads in each
# arm, so that low-coverage last exons cannot produce a spurious null.
pc = pdz[pdz.design.isin(good)]
_, n100 = summarise(pc[(pc.inc_kd + pc.can_kd >= 100) & (pc.inc_ctrl + pc.can_ctrl >= 100)], "pc100")
num.update(n100)
# Sensitivity: expressed events. Only design-level measurements with at least 5 inclusion reads over both arms, so
# that events with (almost) no inclusion reads, whose ratio reflects sequencing depth alone, do not drive the result.
_, ninc = summarise(pc[pc.inc_kd + pc.inc_ctrl >= 5], "pcinc5")
num.update(ninc)
low = pc[pc.cls == "ALE"].assign(low=lambda x: x.inc_kd + x.inc_ctrl < 5).groupby("event").low.all()
num["nmd_pc_ale_frac_events_inc_lt5_all_designs"] = round(float(low.mean()), 3)

# Same-gene comparison: haploinsufficient genes with at least one measurable one-sided last
# exon and at least one measurable annotated poison exon in the passing designs. Gene-level value = median over the
# gene's events; classes compared within genes with a two-sided Wilcoxon signed-rank test.
a_g = agg[(agg.cls == "ALE") & agg.gene.isin(HI3)].groupby("gene").median_log2fc.median()
p_g = agg[(agg.cls == "PE") & agg.gene.isin(HI3)].groupby("gene").median_log2fc.median()
both = sorted(set(a_g.index) & set(p_g.index))
if len(both) < 10:
    raise SystemExit(f"same-gene comparison has only {len(both)} genes")
a_b, p_b = a_g.loc[both], p_g.loc[both]
num["nmd_pc_samegene_genes"] = len(both)
num["nmd_pc_samegene_ale_median_fold"] = round(float(2 ** a_b.median()), 2)
num["nmd_pc_samegene_pe_median_fold"] = round(float(2 ** p_b.median()), 2)
num["nmd_pc_samegene_frac_pe_higher"] = round(float((p_b > a_b).mean()), 3)
num["nmd_pc_samegene_wilcoxon_p"] = float(stats.wilcoxon(p_b, a_b, alternative="two-sided").pvalue)
json.dump(num, open(RES / "numbers_05.json", "w"), indent=1)
print(json.dumps(num, indent=1))
print(agg[agg.cls == "ALE"].sort_values("median_log2fc", ascending=False).head(15).to_string())
for g in ["SCN1A", "SRSF3", "SRSF7", "SRSF2", "SRSF6", "TRA2B", "OPA1", "SYNGAP1"]:
    print(agg[agg.gene == g].to_string(header=False))
