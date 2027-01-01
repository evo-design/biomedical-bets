#!/usr/bin/env python3
"""Merge per-step numbers into numbers.json and add a few derived quantities used in the text.

Derived:
  living_* : census events (F6) with usage in at least one living cohort (>= 50 reads), all and autosomal only
  ceiling  : fold change of full-length mRNA from one allele if every ALE transcript were redirected, 1 / (1 - usage),
             assuming unchanged transcription and equal stability of the redirected transcripts.
"""
import json
import pandas as pd
from common import RES

num = {}
for f in ["numbers_03.json", "numbers_05.json", "numbers_06.json", "numbers_07b.json"]:
    d = json.load(open(RES / f))
    dup = set(d) & set(num)
    if dup:
        raise SystemExit(f"duplicate keys in {f}: {sorted(dup)[:5]}")
    num.update(d)

filt = pd.read_csv(RES / "junction_candidates_filtered.tsv", sep="\t")
liv = pd.read_csv(RES / "living_psi.tsv", sep="\t")
f6 = filt[filt.F6]
w = liv.pivot_table(index="event", columns="cohort", values="psi").reindex(f6.event)
mx = w.max(axis=1)
auto = f6.set_index("event").chrom.ne("chrX").reindex(w.index)
num["living_F6_events_measured"] = int(mx.notna().sum())
for t in (0.05, 0.10):
    k = int(t * 100)
    num[f"living_F6_events_ge{k}pct"] = int((mx >= t).sum())
    num[f"living_F6_genes_ge{k}pct"] = int(f6.set_index("event").loc[mx.index[mx >= t], "gene"].nunique())
    num[f"living_F6_auto_events_ge{k}pct"] = int(((mx >= t) & auto).sum())
    num[f"living_F6_auto_genes_ge{k}pct"] = int(f6.set_index("event").loc[mx.index[(mx >= t) & auto], "gene"].nunique())
num["F6_events_chrX"] = int((f6.chrom == "chrX").sum())
num["F6_genes_chrX"] = int(f6.loc[f6.chrom == "chrX", "gene"].nunique())

for k in [k for k in num if k.endswith("_median_log2_ratio")]:
    num[k.replace("_median_log2_ratio", "_median_fold")] = round(2 ** num[k], 2)

leads = json.load(open(RES / "leads.json"))
for ev, d in leads.items():
    g = d["gene"]
    for k, v in d.items():
        if isinstance(v, dict):
            for kk, vv in v.items():
                num[f"lead_{g}_{k}_{kk}"] = vv
        else:
            num[f"lead_{g}_{k}"] = v
    for coh in ["heart_surgical", "ipsc_cm", "brain_surgical", "neurons"]:
        p = d.get(f"living_{coh}_psi")
        if p is not None:
            num[f"lead_{g}_ceiling_{coh}"] = round(1 / (1 - p), 3)

# ---- Lead sensitivity ------------------------------------------------------------------------------------------
# Lead sensitivity: ceilings without the study that contributes most entry reads, and in healthy-heart samples;
# the resulting level of a heterozygous heart (half of normal times the ceiling, in % of normal).
for ev, d in leads.items():
    g = d["gene"]
    for k in [k for k in d if k.startswith("sens_") and k.endswith("_largest_study")]:
        coh = k[len("sens_"):-len("_largest_study")]
        big = d[k]
        p = d[f"sens_{coh}_without_{big}"]["psi"]
        num[f"lead_{g}_ceiling_{coh}_without_largest"] = round(1 / (1 - p), 3)
        num[f"lead_{g}_het_pct_{coh}_without_largest"] = round(100 * 0.5 / (1 - p))
        num[f"lead_{g}_het_pct_{coh}"] = round(100 * 0.5 * num[f"lead_{g}_ceiling_{coh}"])
        # the largest study's share of all reads (entry + canonical) in the pooled usage, beside its entry-read share
        num[f"lead_{g}_sens_{coh}_largest_study_read_share"] = round(
            1 - d[f"sens_{coh}_without_{big}"]["reads"] / d[f"sens_{coh}_reads_total"], 3)
        # per-study usage in whole percent, and the range over all studies except the highest
        st = {kk[len(f"study_{coh}_"):]: v["psi"] for kk, v in d.items()
              if kk.startswith(f"study_{coh}_") and isinstance(v, dict) and v["psi"] is not None}
        num[f"lead_{g}_{coh}_n_studies"] = len(st)
        srt = sorted(st.values())
        num[f"lead_{g}_{coh}_study_pct_range_excl_highest"] = [round(100 * srt[0]), round(100 * srt[-2])]
pk = leads["PKP2_i1_32894778"]
hp = pk["sens_heart_surgical_group_SRP186138_healthy"]["psi"]
num["lead_PKP2_ceiling_heart_surgical_healthy"] = round(1 / (1 - hp), 3)
# Largest possible gain in output from the healthy allele, in % (100 * u / (1 - u)), for the three heart estimates
pooled = pk["living_heart_surgical_psi"]
loo = pk[f"sens_heart_surgical_without_{pk['sens_heart_surgical_largest_study']}"]["psi"]
num["lead_PKP2_gain_pct_heart_surgical"] = round(100 * pooled / (1 - pooled))
num["lead_PKP2_gain_pct_heart_surgical_without_largest"] = round(100 * loo / (1 - loo))
num["lead_PKP2_gain_pct_heart_surgical_healthy"] = round(100 * hp / (1 - hp))

# Cohort sizes (runs) of the living-tissue cohorts
coh_def = json.load(open(RES / "living_cohorts.json"))
for coh, studies in coh_def.items():
    num[f"living_cohort_runs_{coh}"] = int(sum(len(v) for v in studies.values()))
    num[f"living_cohort_studies_{coh}"] = len(studies)

# Census post-mortem filter (F6): events whose highest-usage tissue had too few samples with >= 10 reads for the
# ischaemia correlation, so that only the low-ischaemia and high-RNA-integrity quartile tests applied
num["census_F6_events_no_isch_corr"] = int(f6.isch_rho.isna().sum())
num["census_F6_events_whole_blood_top"] = int((f6.top_tissue == "Whole Blood").sum())

# KCNH2 intron 9 calibration: distance of each annotated intron 9 isoform end to its PolyASite cluster
iso = pd.read_csv(RES / "gencode_ipa_ale_isoforms.tsv", sep="\t")
k9 = iso[(iso.gene == "KCNH2") & (iso.intron_k == 9) & iso.polyasite_any]
dist = sorted(int(abs(r.tes - int(str(r.polyasite_id).split(":")[1]))) for r in k9.itertuples())
if not dist:
    raise SystemExit("no PolyASite-supported KCNH2 intron 9 isoform ends")
num["calib_KCNH2_i9_end_to_polyasite_nt"] = dist
num["calib_KCNH2_i9_polyasite_nprot"] = int(k9.polyasite_nprot.max())
json.dump(num, open(RES.parent / "numbers.json", "w"), indent=1)
print(len(num), "numbers")
for k in sorted(num):
    if k.startswith("living_") or "ceiling" in k or k.startswith("F6_"):
        print(k, num[k])
