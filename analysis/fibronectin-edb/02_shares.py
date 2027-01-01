#!/usr/bin/env python3
"""EDB share and amount per sample, per GTEx tissue, per TCGA tumor type, and the comparisons the page cites.

Share = mean(EDB inclusion junctions) / (mean inclusion + exon 24-26 skip); informative when mean inclusion + skip >= 20
reads. Amount = mean inclusion reads per million junction reads of the sample (RPM). TCGA: one sample per case and
sample kind (vial A first, then most input reads). GTEx: all v8 samples except cultured cells and the bone marrow
(leukemia) line. GTEx and HPA samples sequenced in more than one run (lanes of the same library, or a resequenced
sample) count once: their junction reads and junction coverage are summed over runs (GTEx by SAMPID, HPA by
sample accession) before the share and amount are computed.

Outputs: results/sample_shares.tsv.gz, gtex_by_tissue.tsv, tcga_primary_by_type.tsv, tcga_adjacent_by_type.tsv,
paired_by_type.tsv, postmortem_strata.tsv, hpa_by_tissue.tsv, results/n02.json
"""
from scipy import stats
from common import *

RES.mkdir(parents=True, exist_ok=True)
N = {}

# ------------------------------------------------------------------ junction coordinates from GENCODE v44 MANE
rows = []
with gzip.open(GTF, "rt") as f:
    for ln in f:
        if 'gene_name "FN1";' not in ln or "MANE_Select" not in ln:
            continue
        p = ln.split("\t")
        if p[2] == "exon":
            rows.append((int(re.search(r"exon_number (\d+)", p[8]).group(1)), int(p[3]), int(p[4]), p[6],
                         re.search(r'transcript_id "([^"]+)"', p[8]).group(1)))
ex = pd.DataFrame(rows, columns=["n", "start", "end", "strand", "tx"]).set_index("n").sort_index()
assert (ex.strand == "-").all() and ex.tx.nunique() == 1
# minus strand: exon 24 lies 5' (higher coordinates); an intron runs from the end of the downstream exon + 1 to the start
# of the upstream exon - 1
intron = lambda up, down: (int(ex.loc[down, "end"]) + 1, int(ex.loc[up, "start"]) - 1)
mane = {"inc1": intron(24, 25), "inc2": intron(25, 26), "skip": intron(24, 26)}
if mane != J:
    raise SystemExit(f"junction coordinates differ from GENCODE v44 MANE: {mane} vs {J}")
edb_nt = int(ex.loc[25, "end"] - ex.loc[25, "start"] + 1)
N["mane"] = {"transcript": ex.tx.iloc[0], "edb_exon_number": 25, "edb_exon_nt": edb_nt, "edb_exon_aa": edb_nt // 3,
             "n_exons": int(len(ex))}
print("MANE", N["mane"], flush=True)

# ------------------------------------------------------------------ TCGA samples
tc = pd.read_csv(SNAP / "tcgav2_samples.tsv", sep="\t", low_memory=False,
                 usecols=["rail_id", "tcga_barcode", "gdc_cases.project.project_id", "gdc_cases.case_id",
                          "gdc_cases.samples.sample_type", "star.number_of_input_reads", "junction_coverage"])
tc.columns = ["rail_id", "barcode", "project", "case_id", "sample_type", "n_input_reads", "junction_coverage"]
tc["project"] = tc.project.str.replace("TCGA-", "", regex=False)
st = tc.sample_type.fillna("")
kind = np.select([st.str.match(r"(?i)^primary tumor"), st.str.contains("(?i)metasta"), st.str.contains("(?i)recurrent"),
                  st.str.contains("(?i)solid tissue normal"), st.str.contains("(?i)blood derived cancer")],
                 ["primary_tumor", "metastatic", "recurrent", "normal_adjacent", "blood_cancer"], "other")
tc["kind"] = kind
tc.loc[(tc.project == "LAML") & (tc.kind == "blood_cancer"), "kind"] = "primary_tumor"
tc["vial"] = tc.barcode.str.slice(15, 16)
tc = tc.sort_values(["case_id", "kind", "vial", "n_input_reads", "rail_id"],
                    ascending=[True, True, True, False, True]).reset_index(drop=True)
tc["is_case_rep"] = tc.groupby(["case_id", "kind"]).cumcount() == 0
jt = junction_table("tcgav2")
miss = jt.index[~jt.index.isin(tc.rail_id)]
if len(miss):
    raise SystemExit(f"{len(miss)} TCGA rail_ids with EDB reads are not in the sample table")
tc = add_metrics(tc.merge(jt, left_on="rail_id", right_index=True, how="left").fillna({"inc1": 0, "inc2": 0, "skip": 0}))
N["tcga"] = {"n_samples": int(len(tc)), "n_case_rep": int(tc.is_case_rep.sum())}

# ------------------------------------------------------------------ GTEx samples
gcols = ["rail_id", "study", "SAMPID", "SUBJID", "SMTSD", "DTHHRDY", "SMTSISCH", "SMPTHNTS", "SMRIN", "junction_coverage"]
gs = pd.read_csv(SNAP / "gtexv2_samples.tsv", sep="\t", low_memory=False, usecols=gcols)
jg = junction_table("gtexv2")
miss = jg.index[~jg.index.isin(gs.rail_id)]
if len(miss):
    raise SystemExit(f"{len(miss)} GTEx rail_ids with EDB reads are not in the sample table")
N["gtex_all_samples"] = int(len(gs))
gs = gs[(gs.study != "BONE_MARROW") & gs.SMTSD.notna() & ~gs.SMTSD.astype(str).str.startswith("Cells -")]
gs = gs.merge(jg, left_on="rail_id", right_index=True, how="left").fillna({"inc1": 0, "inc2": 0, "skip": 0})
N["gtex_tissue_runs"] = int(len(gs))
if (gs.groupby("SAMPID").SMTSD.nunique() > 1).any():
    raise SystemExit("a GTEx SAMPID maps to more than one tissue")
agg = {c: "sum" for c in ["inc1", "inc2", "skip", "junction_coverage"]}
agg.update({c: "first" for c in ["study", "SUBJID", "SMTSD", "DTHHRDY", "SMTSISCH", "SMPTHNTS", "SMRIN"]})
agg["rail_id"] = "min"
gs = add_metrics(gs.sort_values("rail_id").groupby("SAMPID", as_index=False).agg(agg))
N["gtex_tissue_samples"] = int(len(gs))

# ------------------------------------------------------------------ HPA (ERP003613) samples
hp = pd.read_csv(SNAP / "hpa_samples.tsv", sep="\t", low_memory=False,
                 usecols=["rail_id", "sample_acc", "sample_attributes", "junction_coverage"])
hp["tissue"] = hp.sample_attributes.str.extract(r"organism part;;([^|]+)")[0]
jh = junction_table("hpa")
hp = hp.merge(jh, left_on="rail_id", right_index=True, how="left").fillna({"inc1": 0, "inc2": 0, "skip": 0})
N["hpa_n_runs"] = int(len(hp))
if (hp.groupby("sample_acc").tissue.nunique() > 1).any():
    raise SystemExit("an HPA sample accession maps to more than one tissue")
hp = add_metrics(hp.sort_values("rail_id").groupby("sample_acc", as_index=False).agg(
    rail_id=("rail_id", "min"), tissue=("tissue", "first"), inc1=("inc1", "sum"), inc2=("inc2", "sum"),
    skip=("skip", "sum"), junction_coverage=("junction_coverage", "sum")))
N["hpa_n_samples"] = int(len(hp))

# ------------------------------------------------------------------ per-sample table
out = pd.concat([
    tc.assign(source="TCGA", group=tc.project)[["source", "group", "kind", "rail_id", "barcode", "case_id",
                                                 "is_case_rep", "inc1", "inc2", "skip", "junction_coverage",
                                                 "share", "rpm"]],
    gs.assign(source="GTEx", group=gs.SMTSD, kind="normal_tissue")[["source", "group", "kind", "rail_id", "SAMPID",
                                                                     "SUBJID", "DTHHRDY", "SMTSISCH", "inc1", "inc2",
                                                                     "skip", "junction_coverage", "share", "rpm"]],
    hp.assign(source="HPA", group=hp.tissue, kind="normal_tissue")[["source", "group", "kind", "rail_id", "sample_acc",
                                                                     "inc1", "inc2", "skip", "junction_coverage",
                                                                     "share", "rpm"]],
]).sort_values(["source", "group", "rail_id"])
out.to_csv(RES / "sample_shares.tsv.gz", sep="\t", index=False, float_format="%.6g", compression=GZ)

# ------------------------------------------------------------------ TCGA primary tumors and adjacent normal by type
pt = tc[(tc.kind == "primary_tumor") & tc.is_case_rep]
adj = tc[(tc.kind == "normal_adjacent") & tc.is_case_rep]


def by_group(d, key):
    rows = []
    for g, x in d.groupby(key):
        sh = x.loc[x.informative, "share"]
        m, lo, hi = boot_median(sh) if len(sh) >= MIN_N else (float(sh.median()) if len(sh) else np.nan, np.nan, np.nan)
        rows.append({"group": g, "n_all": len(x), "n_inf": int(len(sh)), "median_share": m, "ci_lo": lo, "ci_hi": hi,
                     "median_rpm": float(x.rpm.median())})
    return pd.DataFrame(rows).sort_values("group").reset_index(drop=True)


T = by_group(pt, "project")
T.to_csv(RES / "tcga_primary_by_type.tsv", sep="\t", index=False, float_format="%.6g")
A = by_group(adj, "project")
A.to_csv(RES / "tcga_adjacent_by_type.tsv", sep="\t", index=False, float_format="%.6g")
T33 = T[T.n_inf >= MIN_N].set_index("group")

lead = pt[pt.project.isin(LEAD)]
li = lead[lead.informative]
m, lo, hi = boot_median(li.share)
rm, rlo, rhi = boot_median(lead.rpm)
LEAD_RPM = rm
N["lead"] = {"types": LEAD, "n_all": int(len(lead)), "n_inf": int(len(li)), "median_share": m, "ci": [lo, hi],
             "median_rpm": rm, "rpm_ci": [rlo, rhi]}
N["tumor_types"] = {"n_types": int(len(T33)), "median_of_type_median_rpm": float(T33.median_rpm.median()),
                    "median_of_type_median_share": float(T33.median_share.median()),
                    "max_type": T33.median_share.idxmax(), "max_share": float(T33.median_share.max()),
                    "min_type": T33.median_share.idxmin(), "min_share": float(T33.median_share.min())}
print("lead", N["lead"], flush=True)

# ------------------------------------------------------------------ GTEx tissues
rows = []
for g, x in gs.groupby("SMTSD"):
    sh = x.loc[x.informative, "share"]
    mm, l, h = boot_median(sh) if len(sh) >= MIN_N else (float(sh.median()) if len(sh) else np.nan, np.nan, np.nan)
    r = float(x.rpm.median())
    rows.append({"tissue": g, "n_all": len(x), "n_inf": int(len(sh)), "median_share": mm, "ci_lo": l, "ci_hi": h,
                 "median_rpm": r, "rpm_fold_vs_lead": r / LEAD_RPM,
                 "types_below_share": int((T33.median_share < mm).sum()),
                 "types_higher_rpm": int((T33.median_rpm > r).sum())})
G = pd.DataFrame(rows).sort_values("median_share", ascending=False).reset_index(drop=True)
G.to_csv(RES / "gtex_by_tissue.tsv", sep="\t", index=False, float_format="%.6g")
G10 = G[G.n_inf >= MIN_N].set_index("tissue")
N["gtex_tissues"] = {"n_tissues": int(len(G10)), "n_median_ge_10pct": int((G10.median_share >= 0.10).sum()),
                     "n_above_lead_median": int((G10.median_share > m).sum()),
                     "n_lower_ci_above_lead_median": int((G10.ci_lo > m).sum())}
for t in list(ORGANS) + ARTERIES + ["Liver", "Lung", "Bladder", "Colon - Sigmoid", "Ovary", "Esophagus - Muscularis",
                                    "Esophagus - Mucosa", "Breast - Mammary Tissue", "Kidney - Cortex", "Thyroid"]:
    r = G.set_index("tissue").loc[t]
    N.setdefault("gtex", {})[t] = {k: (float(v) if not isinstance(v, str) else v) for k, v in r.items()}
# tumor types above each organ
for t in ORGANS:
    v = G10.loc[t, "median_share"]
    above = T33[T33.median_share >= v].sort_values("median_share", ascending=False)
    N["gtex"][t]["types_above"] = {k: float(s) for k, s in above.median_share.items()}
    N["gtex"][t]["share_minus_lead_points"] = 100 * (v - m)
    N["gtex"][t]["share_over_lead"] = v / m
N["organ_share_range"] = [float(G10.loc[list(ORGANS), "median_share"].min()),
                          float(G10.loc[list(ORGANS), "median_share"].max())]
N["organ_types_below_range"] = [int(G10.loc[list(ORGANS), "types_below_share"].min()),
                                int(G10.loc[list(ORGANS), "types_below_share"].max())]

# ------------------------------------------------------------------ same organ: tumor, adjacent normal
N["same_organ"] = {}
for p in ["PRAD", "COAD", "READ", "STAD", "BLCA"] + LEAD:
    tr, ar = T.set_index("group").loc[p], A.set_index("group").reindex([p]).iloc[0]
    N["same_organ"][p] = {"tumor_median": float(tr.median_share), "tumor_ci": [float(tr.ci_lo), float(tr.ci_hi)],
                          "tumor_n_inf": int(tr.n_inf), "tumor_rpm": float(tr.median_rpm),
                          "adjacent_median": float(ar.median_share), "adjacent_n_inf": float(ar.n_inf),
                          "adjacent_ci": [float(ar.ci_lo), float(ar.ci_hi)], "adjacent_rpm": float(ar.median_rpm)}
# colon RPM against tumor types
c = G10.loc["Colon - Transverse"]
N["amount"] = {"lead_rpm": LEAD_RPM, "median_type_rpm": float(T33.median_rpm.median()),
               "colon_types_lower_rpm": int((T33.median_rpm < c.median_rpm).sum()),
               "prostate_types_higher_rpm": int(G10.loc["Prostate", "types_higher_rpm"]),
               "stomach_types_higher_rpm": int(G10.loc["Stomach", "types_higher_rpm"]),
               "colon_types_higher_rpm": int(c.types_higher_rpm)}
for t in list(ORGANS) + ARTERIES:
    N["amount"][t] = {"rpm": float(G10.loc[t, "median_rpm"]), "fold_vs_lead": float(G10.loc[t, "rpm_fold_vs_lead"])}
for p in ["PRAD", "COAD", "READ", "STAD"]:
    N["amount"][p] = float(T33.loc[p, "median_rpm"])

# ------------------------------------------------------------------ paired tumor and adjacent normal (same case)
P = pt[pt.informative][["case_id", "project", "share", "rpm"]].merge(
    adj[adj.informative][["case_id", "share", "rpm"]], on="case_id", suffixes=("_t", "_n"))
P["diff"] = P.share_t - P.share_n
rows = []
for p, d in P.groupby("project"):
    if len(d) < MIN_N:
        continue
    w = stats.wilcoxon(d.share_t, d.share_n)
    wr = stats.wilcoxon(d.rpm_t, d.rpm_n)
    rows.append({"project": p, "n_pairs": len(d), "median_tumor": float(d.share_t.median()),
                 "median_normal": float(d.share_n.median()), "median_diff": float(d["diff"].median()),
                 "mean_diff": float(d["diff"].mean()), "frac_tumor_higher": float((d["diff"] > 0).mean()),
                 "wilcoxon_p": float(w.pvalue),
                 # amount (EDB inclusion reads per million junction reads) in the same pairs
                 "median_rpm_tumor": float(d.rpm_t.median()), "median_rpm_normal": float(d.rpm_n.median()),
                 "median_rpm_log2_ratio": float(np.median(np.log2((d.rpm_t + 0.1) / (d.rpm_n + 0.1)))),
                 "frac_rpm_tumor_higher": float((d.rpm_t > d.rpm_n).mean()), "wilcoxon_p_rpm": float(wr.pvalue)})
PR = pd.DataFrame(rows).sort_values("median_diff").reset_index(drop=True)
PR.to_csv(RES / "paired_by_type.tsv", sep="\t", index=False, float_format="%.6g")
N["paired"] = {r["project"]: {k: v for k, v in r.items() if k != "project"} for r in PR.to_dict("records")}
DG = ["LIHC", "BRCA", "LUAD", "KIRC", "HNSC", "THCA"]   # tumor-preferred EDB inclusion (Danan-Gotthold et al. 2015)
dg = PR[PR.project.isin(DG)]
N["paired_summary"] = {"n_types": int(len(PR)), "n_tumor_higher_p05": int(((PR.median_diff > 0) & (PR.wilcoxon_p < 0.05)).sum()),
                       "n_tumor_lower_p05": int(((PR.median_diff < 0) & (PR.wilcoxon_p < 0.05)).sum()),
                       "dg_types_tested": sorted(dg.project), "dg_tumor_higher_p05": int(((dg.median_diff > 0) &
                                                                                         (dg.wilcoxon_p < 0.05)).sum())}
# adjacent normal share of the Danan-Gotthold organs (low baseline)
N["adjacent_dg"] = {p: float(A.set_index("group").loc[p, "median_share"]) for p in DG + ["LUSC"]}

# ------------------------------------------------------------------ post-mortem checks: Hardy scale and ischemic time
HARDY = {"ventilator (Hardy 0)": [0], "fast death (Hardy 1-2)": [1, 2], "slow death (Hardy 3-4)": [3, 4]}
rows = []
for t in list(ORGANS):
    x = gs[(gs.SMTSD == t) & gs.informative].copy()
    for lab, codes in HARDY.items():
        sh = x[x.DTHHRDY.isin(codes)].share
        mm, l, h = boot_median(sh)
        rows.append({"tissue": t, "stratum": lab, "kind": "hardy", "n_inf": int(len(sh)), "median_share": mm,
                     "ci_lo": l, "ci_hi": h})
    x = x[x.SMTSISCH.notna()]
    x["q"] = pd.qcut(x.SMTSISCH.rank(method="first"), 4, labels=[1, 2, 3, 4]).astype(int)
    for q, d in x.groupby("q"):
        mm, l, h = boot_median(d.share)
        rows.append({"tissue": t, "stratum": f"ischemic Q{q}", "kind": "ischemic", "n_inf": int(len(d)),
                     "median_share": mm, "ci_lo": l, "ci_hi": h, "ischemic_min_lo": float(d.SMTSISCH.min()),
                     "ischemic_min_hi": float(d.SMTSISCH.max())})
    rho = stats.spearmanr(x.SMTSISCH, x.share)
    N.setdefault("postmortem", {})[t] = {"rho_ischemic": float(rho.statistic), "p_ischemic": float(rho.pvalue),
                                         "n": int(len(x))}
    h0 = x[x.DTHHRDY == 0].share
    hs = x[x.DTHHRDY.isin([1, 2, 3, 4])].share
    N["postmortem"][t]["mwu_p_ventilator_vs_other"] = float(stats.mannwhitneyu(h0, hs).pvalue)
S = pd.DataFrame(rows)
S.to_csv(RES / "postmortem_strata.tsv", sep="\t", index=False, float_format="%.6g")
for r in S.to_dict("records"):
    N["postmortem"][r["tissue"]][r["stratum"]] = {"n": r["n_inf"], "median": r["median_share"],
                                                  "ci": [r["ci_lo"], r["ci_hi"]]}
lowest = S.loc[S.groupby("tissue").median_share.idxmin()]
N["postmortem_lowest_stratum"] = {r["tissue"]: {"stratum": r["stratum"], "median": r["median_share"],
                                                "ci_lo": r["ci_lo"]} for r in lowest.to_dict("records")}

# ------------------------------------------------------------------ HPA
rows = []
for t, d in hp.groupby("tissue"):
    sh = d.loc[d.informative, "share"]
    mm, l, h = boot_median(sh) if len(sh) >= 3 else (float(sh.median()) if len(sh) else np.nan, np.nan, np.nan)
    rows.append({"tissue": t, "n_all": len(d), "n_inf": int(len(sh)), "median_share": mm, "ci_lo": l, "ci_hi": h})
H = pd.DataFrame(rows).sort_values("tissue").reset_index(drop=True)
H.to_csv(RES / "hpa_by_tissue.tsv", sep="\t", index=False, float_format="%.6g")
N["hpa"] = {r["tissue"]: {k: v for k, v in r.items() if k != "tissue"} for r in H.to_dict("records")
            if r["tissue"] in ("prostate", "colon", "stomach", "bladder", "liver", "lung", "small intestine",
                               "esophagus", "kidney", "thyroid", "breast")}
N["hpa_n_tissues"] = int(hp.tissue.nunique())

dump(N, RES / "n02.json")
print(json.dumps({k: N[k] for k in ["lead", "tumor_types", "gtex_tissues", "organ_share_range", "amount",
                                    "paired_summary", "postmortem_lowest_stratum"]}, indent=1, default=float))
print(G10[["n_inf", "median_share", "types_below_share", "median_rpm", "rpm_fold_vs_lead"]].loc[list(ORGANS) + ARTERIES])
print(PR.to_string())
print(S.to_string())
print(H.to_string())
