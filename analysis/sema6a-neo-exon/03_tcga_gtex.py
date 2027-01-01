#!/usr/bin/env python3
"""Per-library counts of the SEMA6A cassette junctions in GTEx v8 and TCGA (recount3 via Snaptron), usage, abundance,
artefact checks, the RNA window test (junction against total SEMA6A, PMEL as positive control), count thresholds by
local depth, and a cassette atlas across every GTEx tissue and TCGA project.

Writes results/persample_tcga_gtex.tsv.gz, results/groups.tsv, results/atlas.tsv, results/depth_bins.tsv,
results/window_test.tsv and results/tcga_gtex.json."""
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr
from statsmodels.stats.contingency_tables import StratifiedTable

from sema import (ADRENAL, CORD, DONOR_A, GENES, GTEX_TPM, J, MET, MIN_LOCAL, NERVE, PRIM, RES, SKIN_LL, SKIN_SP, SNAP,
                  boot_median, boot_ratio, boot_ratios, dump, gene_coverage, junction_counts, junction_row, parse_samples,
                  pct_inf, read_region, write_tsv)

COLS = {"gtexv2": ["rail_id", "SMTSD", "SUBJID"], "tcgav2": ["rail_id", "study", "cgc_sample_sample_type", "tcga_barcode"]}
NORM = ["junction_coverage", "star.uniquely_mapped_reads_number", "star.average_input_read_length", "star.all_mapped_reads"]

frames, ann = [], {}
for comp in ["tcgav2", "gtexv2"]:
    md = pd.read_csv(SNAP / f"{comp}_samples.tsv", sep="\t", quoting=3, usecols=COLS[comp] + NORM, low_memory=False)
    md = md.set_index("rail_id").sort_index()
    if comp == "gtexv2":
        md["grp"] = "GTEx|" + md.SMTSD.astype(str)
        md["donor"] = md.SUBJID.astype(str)
    else:
        md["grp"] = "TCGA|" + md.study.astype(str) + "|" + md.cgc_sample_sample_type.astype(str)
        md["donor"] = md.tcga_barcode.astype(str).str[:12]
    reg = read_region(comp)
    for k, (s, e) in J.items():
        c = junction_counts(reg, s, e)
        if (~c.index.isin(md.index)).any():
            raise SystemExit(f"{comp} {k}: rail_ids missing from sample table")
        md[k] = c.reindex(md.index, fill_value=0.0)
        r = junction_row(reg, s, e)
        ann[f"{comp}_{k}"] = dict(motif=f"{r.left_motif}/{r.right_motif}", samples=int(r.samples_count),
                                  coverage=int(r.coverage_sum), annotated=int(r.annotated),
                                  left_annotated=str(r.left_annotated), right_annotated=str(r.right_annotated))
    shared = reg[reg.end == DONOR_A]
    tot = pd.Series(0.0, index=md.index)
    for _, r in shared.iterrows():
        tot = tot.add(parse_samples(r["samples"]).reindex(md.index, fill_value=0.0), fill_value=0.0)
    md["donorA_all"] = tot
    ann[f"{comp}_n_junctions_sharing_donor"] = int(len(shared))
    for g in GENES:
        md[f"{g}_bp"] = gene_coverage(comp, g).reindex(md.index, fill_value=0.0)
    md["comp"] = comp
    frames.append(md[["comp", "grp", "donor", *J, "donorA_all", *NORM, *[f"{g}_bp" for g in GENES]]])
P = pd.concat(frames)
P.index.name = "rail_id"
P = P.reset_index()

# ---- metrics ----
P["local"] = P.J1 + P.S
P["usage"] = np.where(P.local >= MIN_LOCAL, P.J1 / P.local.where(P.local > 0, 1), np.nan)
P["usage_donor"] = np.where(P.donorA_all >= MIN_LOCAL, P.J1 / P.donorA_all.where(P.donorA_all > 0, 1), np.nan)
inc3, exc2 = (P.J1 + P.J1b + P.J2) / 2.0, P.S + P.Sb
P["usage_cassette"] = np.where(inc3 + exc2 >= MIN_LOCAL, inc3 / (inc3 + exc2).where(inc3 + exc2 > 0, 1), np.nan)
P["inc"] = (P.J1 + P.J2) / 2.0                                    # cassette inclusion reads (mean of both sides)
P["usage_inc"] = np.where(P.inc + P.S >= MIN_LOCAL, P.inc / (P.inc + P.S).where(P.inc + P.S > 0, 1), np.nan)
P["J1_per_M_jx"] = P.J1 / P.junction_coverage * 1e6
P["inc_per_M_jx"] = P.inc / P.junction_coverage * 1e6
mapped_bases = P["star.uniquely_mapped_reads_number"] * P["star.average_input_read_length"]
for g in GENES:
    P[f"{g}_norm"] = P[f"{g}_bp"] / mapped_bases * 1e9            # coverage per 10^9 uniquely mapped bases
P["J1_per_10M_mapped"] = P.J1 / P["star.all_mapped_reads"] * 1e7
P["jx_per_uniq"] = P.junction_coverage / P["star.uniquely_mapped_reads_number"]
P = P.sort_values(["comp", "rail_id"]).reset_index(drop=True)
write_tsv(P, "persample_tcga_gtex.tsv.gz", gz=True)

# ---- group summaries (every GTEx tissue and TCGA project x sample type) ----
rows = []
for g, z in P.groupby("grp", sort=True):
    u = z.usage.dropna()
    ui = z.usage_inc.dropna()
    rows.append(dict(
        grp=g, n=len(z), donors=z.donor.nunique(), J1_ge2=int((z.J1 >= 2).sum()), J1_ge5=int((z.J1 >= 5).sum()),
        J2_ge5=int((z.J2 >= 5).sum()), donors_J1_ge2=z[z.J1 >= 2].donor.nunique(),
        n_inf=len(u), usage_median=u.median() if len(u) else np.nan,
        usage_q25=u.quantile(0.25) if len(u) else np.nan, usage_q75=u.quantile(0.75) if len(u) else np.nan,
        usage_ge10=int((u >= 0.10).sum()), n_inf_donor=int(z.usage_donor.notna().sum()),
        usage_donor_median=z.usage_donor.median(), n_inf_cassette=int(z.usage_cassette.notna().sum()),
        usage_cassette_median=z.usage_cassette.median(), n_inf_inc=len(ui),
        usage_inc_median=ui.median() if len(ui) else np.nan,
        J1_per_M_jx_median=z.J1_per_M_jx.median(), J1_per_M_jx_mean=z.J1_per_M_jx.mean(),
        inc_per_M_jx_median=z.inc_per_M_jx.median(), inc_per_M_jx_mean=z.inc_per_M_jx.mean(),
        SEMA6A_norm_median=z.SEMA6A_norm.median(), PMEL_norm_median=z.PMEL_norm.median(),
        local_median=z.local.median(), J1_mean=z.J1.mean(), J1_per_10M_mapped_median=z.J1_per_10M_mapped.median(),
        jx_per_uniq_median=z.jx_per_uniq.median(), read_length_median=z["star.average_input_read_length"].median()))
G = pd.DataFrame(rows)
write_tsv(G, "groups.tsv")
atlas = G[G.n >= 20].sort_values("inc_per_M_jx_mean", ascending=False).reset_index(drop=True)
write_tsv(atlas, "atlas.tsv")

met, nerve, cord, prim = (P[P.grp == x] for x in (MET, NERVE, CORD, PRIM))
out = {"annotation": ann, "n_libraries": {c: int((P.comp == c).sum()) for c in ["gtexv2", "tcgav2"]}}

# ---- headline: usage in metastatic melanoma vs tibial nerve ----
hd = {}
for col in ["usage", "usage_donor", "usage_cassette", "usage_inc"]:
    a, b = met[col].dropna(), nerve[col].dropna()
    r, lo, hi = boot_ratio(b, a)
    hd[col] = dict(met_median=a.median(), met_n=len(a), nerve_median=b.median(), nerve_n=len(b),
                   met_ci=boot_median(a)[1:], nerve_ci=boot_median(b)[1:],
                   nerve_over_met=r, nerve_over_met_lo=lo, nerve_over_met_hi=hi, mwu_p=mannwhitneyu(a, b).pvalue)
out["headline"] = hd
for name, z in [("met", met), ("nerve", nerve), ("cord", cord), ("prim", prim)]:
    u = z.usage.dropna()
    out[f"counts_{name}"] = dict(n=len(z), donors=z.donor.nunique(), J1_ge2=int((z.J1 >= 2).sum()),
                                 J1_ge5=int((z.J1 >= 5).sum()), frac_J1_ge5=float((z.J1 >= 5).mean()),
                                 n_inf=len(u), frac_inf=len(u) / len(z), usage_median=u.median(),
                                 usage_ge10=int((u >= 0.10).sum()), J1_mean=z.J1.mean(), local_median=z.local.median(),
                                 S_median=z.S.median(), J1_total=int(z.J1.sum()), J2_total=int(z.J2.sum()),
                                 S_total=int(z.S.sum()))
# ---- artefact checks ----
pos = nerve[nerve.J1 >= 2]
out["artefact"] = dict(
    nerve_libs_J1_ge2=len(pos), nerve_donors_J1_ge2=pos.donor.nunique(), nerve_J2_ge1_given_J1_ge2=int((pos.J2 >= 1).sum()),
    frac_J2_given_J1=float((pos.J2 >= 1).mean()),
    rho_nerve=spearmanr(nerve.J1, nerve.J2).correlation, p_nerve=spearmanr(nerve.J1, nerve.J2).pvalue,
    rho_met=spearmanr(met.J1, met.J2).correlation, p_met=spearmanr(met.J1, met.J2).pvalue,
    rho_cord=spearmanr(cord.J1, cord.J2).correlation)

# ---- RNA window test: junction abundance vs total SEMA6A, melanoma over each normal comparator ----
wt = []
for comp_name, grp in [("tibial nerve", NERVE), ("skin suprapubic", SKIN_SP), ("skin lower leg", SKIN_LL),
                       ("spinal cord", CORD), ("adrenal", ADRENAL)]:
    n = P[P.grp == grp]
    for stat in ["median", "mean"]:
        f = getattr(np, stat)
        jn = f(n.J1_per_M_jx)
        jr = f(met.J1_per_M_jx) / jn if jn > 0 else np.inf
        sr = f(met.SEMA6A_norm) / f(n.SEMA6A_norm)
        pn = f(n.PMEL_norm)
        pr = f(met.PMEL_norm) / pn if pn > 0 else np.inf
        wt.append(dict(comparator=comp_name, stat=stat, n_met=len(met), n_normal=len(n), junction_ratio=jr,
                       SEMA6A_ratio=sr, junction_over_total=jr / sr, PMEL_ratio=pr))
W = pd.DataFrame(wt)
write_tsv(W, "window_test.tsv")


def ratio_of_ratios(stat, normal=None, seed=1):
    """Bootstrap CI (2,000 resamples) of [stat(met J1)/stat(normal J1)] / [stat(met SEMA6A)/stat(normal SEMA6A)].
    Resamples in which stat(normal J1) is zero give an infinite ratio; they are kept, so the upper limit is None
    (unbounded) when they exceed 2.5%. Returns the interval and the number of such resamples."""
    normal = nerve if normal is None else normal
    rng = np.random.default_rng(seed)
    a = met[["J1_per_M_jx", "SEMA6A_norm"]].to_numpy()
    b = normal[["J1_per_M_jx", "SEMA6A_norm"]].to_numpy()
    f = getattr(np, stat)
    num, den = [], []
    for _ in range(2000):
        x = a[rng.integers(0, len(a), len(a))]
        y = b[rng.integers(0, len(b), len(b))]
        num.append(f(x[:, 0]) * f(y[:, 1]))
        den.append(f(y[:, 0]) * f(x[:, 1]))
    r = boot_ratios(num, den)
    n_inf = int(np.isinf(r).sum())
    if n_inf:
        print(f"ratio_of_ratios({stat}): {n_inf} of 2000 resamples have a zero normal junction {stat} (kept as +inf)")
    return pct_inf(r), n_inf


win = {r.comparator + "_" + r.stat: r._asdict() for r in W.itertuples(index=False)}
for key, args in [("nerve_median", ("median",)), ("nerve_mean", ("mean",)), ("skin_sp_mean", ("mean", P[P.grp == SKIN_SP])),
                  ("skin_ll_mean", ("mean", P[P.grp == SKIN_LL]))]:
    win[f"{key}_ror_ci"], win[f"{key}_ror_n_inf"] = ratio_of_ratios(*args)
win["J1_ratio_median_ci"] = boot_ratio(met.J1_per_M_jx, nerve.J1_per_M_jx)
win["SEMA6A_ratio_median_ci"] = boot_ratio(met.SEMA6A_norm, nerve.SEMA6A_norm)
out["window"] = win

# ---- normaliser checks (TCGA 2x48 nt vs GTEx 2x76 nt) ----
out["normaliser"] = {name: dict(jx_per_uniq=z.jx_per_uniq.median(), read_length=z["star.average_input_read_length"].median(),
                                J1_per_10M_mapped_median=z.J1_per_10M_mapped.median(),
                                J1_per_M_jx_median=z.J1_per_M_jx.median(), SEMA6A_norm_median=z.SEMA6A_norm.median())
                     for name, z in [("met", met), ("nerve", nerve), ("cord", cord)]}

# ---- count thresholds by local depth (J1 + S) ----
bins = [(0, 19, "<20"), (20, 49, "20-49"), (50, 99, "50-99"), (100, 199, "100-199"), (200, 10 ** 9, ">=200")]
db = []
tables = []
for lo, hi, lab in bins:
    row = dict(bin=lab, lo=lo)
    t = []
    for name, z in [("met", met), ("nerve", nerve)]:
        zz = z[(z.local >= lo) & (z.local <= hi)]
        k = int((zz.J1 >= 5).sum())
        row.update({f"{name}_n": len(zz), f"{name}_J1_ge5": k, f"{name}_frac": k / len(zz) if len(zz) else np.nan,
                    f"{name}_usage_median": zz.usage.median() if lo >= MIN_LOCAL and len(zz) else np.nan})
        t.append([k, len(zz) - k])
    db.append(row)
    if min(sum(t[0]), sum(t[1])) > 0 and lo >= MIN_LOCAL:
        tables.append(np.array(t) + 0.5)
D = pd.DataFrame(db)
write_tsv(D, "depth_bins.tsv")
st = StratifiedTable(tables)
out["depth"] = dict(cmh_or=float(st.oddsratio_pooled), cmh_or_ci=[float(x) for x in st.oddsratio_pooled_confint()],
                    cmh_p=float(st.test_null_odds().pvalue), crude_met_frac=float((met.J1 >= 5).mean()),
                    crude_nerve_frac=float((nerve.J1 >= 5).mean()), local_median_met=float(met.local.median()),
                    local_median_nerve=float(nerve.local.median()),
                    local_ge100_met=float((met.local >= 100).mean()), local_ge100_nerve=float((nerve.local >= 100).mean()))

# ---- atlas highlights (cassette inclusion = mean of J1 and J2 reads) ----
A = atlas.set_index("grp")
out["atlas"] = {g: A.loc[g][["n", "J1_ge5", "n_inf_inc", "usage_inc_median", "inc_per_M_jx_mean", "n_inf", "usage_median",
                             "SEMA6A_norm_median"]].to_dict() for g in [MET, PRIM, NERVE, CORD, ADRENAL, SKIN_SP, SKIN_LL]}
gt = A[A.index.str.startswith("GTEx")]
tc = A[A.index.str.startswith("TCGA")]
out["atlas_rank"] = dict(
    gtex_top=gt.inc_per_M_jx_mean.sort_values(ascending=False).head(6).to_dict(),
    tcga_top=tc.inc_per_M_jx_mean.sort_values(ascending=False).head(4).to_dict(),
    gtex_usage_ge10inf=gt[gt.n_inf >= 50].usage_median.sort_values(ascending=False).head(6).to_dict(),
    n_gtex_tissues=int(len(gt)), n_tcga_groups=int(len(tc)))

# ---- GTEx portal medians (context) ----
tpm = pd.read_csv(GTEX_TPM, sep="\t", skiprows=2)
row = tpm[tpm.Name.str.split(".").str[0] == GENES["SEMA6A"]].iloc[0]
out["gtex_tpm"] = {k: float(row[k]) for k in ["Nerve - Tibial", "Brain - Spinal cord (cervical c-1)", "Adrenal Gland",
                                              "Skin - Not Sun Exposed (Suprapubic)", "Skin - Sun Exposed (Lower leg)"]}
dump(out, RES / "tcga_gtex.json")

print(G[G.grp.isin([MET, PRIM, NERVE, CORD, ADRENAL, SKIN_SP, SKIN_LL])][
    ["grp", "n", "J1_ge2", "J1_ge5", "n_inf", "usage_median", "usage_ge10", "J1_per_M_jx_median", "SEMA6A_norm_median"]].to_string())
for k, v in hd.items():
    print(k, {kk: (round(vv, 5) if isinstance(vv, float) else vv) for kk, vv in v.items()})
print("artefact", out["artefact"])
print(W.to_string())
print("ror CI median", win["nerve_median_ror_ci"], "mean", win["nerve_mean_ror_ci"], "skin", win["skin_sp_mean_ror_ci"], win["skin_ll_mean_ror_ci"])
print(D.to_string())
print("depth", out["depth"])
print("normaliser", out["normaliser"])
print(atlas[["grp", "n", "J1_ge5", "n_inf_inc", "usage_inc_median", "inc_per_M_jx_mean"]].head(15).to_string())
print("tpm", out["gtex_tpm"])
