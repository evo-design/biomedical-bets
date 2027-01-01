"""Step 01: the 1q41 ethylmalonate association and the four control metabolites.

For rs12080335-C: effect on ethylmalonate in five GWAS (CLSA plasma, GCKD urine and plasma, Knight ADRC plasma and
CSF) and on the four control metabolites in CLSA. Regional lead and the p < 1e-8 block in each ethylmalonate GWAS.
Controls at the ten strongest CLSA ethylmalonate variants (aligned to the ethylmalonate-raising allele) and the smallest
control p anywhere in the window. Positive control: at ACADS and ECHDC1, the ethylmalonate lead and the four controls.

Writes results/locus_index_variant.tsv, results/locus_leads.tsv, results/locus_top10_controls.tsv,
results/locus_other_loci.tsv, results/clsa_region.tsv (for Fig. 1A) and results/numbers_01.json.
"""
import numpy as np
import pandas as pd

from common import (CONTROLS, ETHYLMALONATE, ACCESSION, EA, OA, POS, GWS, RESULTS, at, dump, load_gwas)

D = {k: load_gwas(k) for k in list(ETHYLMALONATE) + list(CONTROLS)}
num = {}

# ---------------------------------------------------------------- rs12080335-C in every file
rows = []
for k, d in D.items():
    a = at(d, POS, EA, OA)
    if a is None:
        raise SystemExit(f"rs12080335 not found in {k}")
    rows.append({"file": k, "accession": ACCESSION[k], "trait": "ethylmalonate" if k in ETHYLMALONATE else CONTROLS[k],
                 "cohort": ETHYLMALONATE.get(k, "CLSA plasma"), "beta": a["beta"], "se": a["se"], "z": a["z"],
                 "p": a["p"], "eaf_C": a["eaf"], "n": a["n"], "n_variants_window": len(d)})
idx = pd.DataFrame(rows)
idx.to_csv(RESULTS / "locus_index_variant.tsv", sep="\t", index=False, float_format="%.6g")
for _, r in idx.iterrows():
    num[f"{r.file}_beta"] = round(r.beta, 4)
    num[f"{r.file}_se"] = round(r.se, 4)
    num[f"{r.file}_z"] = round(r.z, 2)
    num[f"{r.file}_p"] = float(f"{r.p:.2g}")
    num[f"{r.file}_eaf_C"] = round(r.eaf_C, 3)
    if pd.notna(r.n):
        num[f"{r.file}_n"] = int(r.n)   # per-variant sample size, where the file gives one
ctrl_z = idx[idx.file.isin(CONTROLS)].set_index("file").z
num["controls_max_abs_z"] = round(ctrl_z.abs().max(), 2)
num["controls_min_p"] = float(f"{idx[idx.file.isin(CONTROLS)].p.min():.2g}")
em_z = num["clsa_ethylmalonate_z"]
num["controls_half_em_z"] = round(em_z / 2, 2)   # the claim fails if a control metabolite reaches |z| >= half the ethylmalonate z
num["n_ethylmalonate_cohorts_positive"] = int((idx[idx.file.isin(ETHYLMALONATE)].z > 0).sum())
num["n_ethylmalonate_files"] = len(ETHYLMALONATE)

# ---------------------------------------------------------------- regional leads and the p < 1e-8 block
leads = []
for k, d in D.items():
    r = d.loc[d.p.idxmin()]
    sig = d[d.p < GWS]
    leads.append({"file": k, "lead_rsid": r.rsid, "lead_pos": int(r.pos), "lead_ea": r.ea, "lead_oa": r.oa,
                  "lead_z": r.z, "lead_p": r.p, "n_p_lt_1e8": len(sig),
                  "block_start": int(sig.pos.min()) if len(sig) else np.nan,
                  "block_end": int(sig.pos.max()) if len(sig) else np.nan})
leads = pd.DataFrame(leads)
leads.to_csv(RESULTS / "locus_leads.tsv", sep="\t", index=False, float_format="%.6g")
L = leads.set_index("file")
c = L.loc["clsa_ethylmalonate"]
num["clsa_lead_is_index"] = bool(c.lead_pos == POS)
num["clsa_lead_rsid"] = c.lead_rsid
num["clsa_n_p_lt_1e8"] = int(c.n_p_lt_1e8)
num["clsa_block_start"] = int(c.block_start)
num["clsa_block_end"] = int(c.block_end)
num["clsa_block_kb"] = int(round((c.block_end - c.block_start) / 1000))
for k in ETHYLMALONATE:
    num[f"{k}_lead_rsid"] = L.loc[k, "lead_rsid"]
    num[f"{k}_lead_p"] = float(f"{L.loc[k, 'lead_p']:.2g}")
    num[f"{k}_lead_kb_from_index"] = int(round((L.loc[k, "lead_pos"] - POS) / 1000))
for k in CONTROLS:
    num[f"{k}_window_min_p"] = float(f"{L.loc[k, 'lead_p']:.2g}")
    # CLSA ethylmalonate at the same variant (aligned lookup), to show whether the control's best variant is shared
    e = at(D["clsa_ethylmalonate"], int(L.loc[k, "lead_pos"]), L.loc[k, "lead_ea"], L.loc[k, "lead_oa"])
    num[f"{k}_window_lead_em_p"] = float(f"{e['p']:.2g}") if e is not None else None
num["controls_window_min_p_lo"] = float(f"{L.loc[list(CONTROLS), 'lead_p'].min():.2g}")
num["controls_window_min_p_hi"] = float(f"{L.loc[list(CONTROLS), 'lead_p'].max():.2g}")
kmin = L.loc[list(CONTROLS), "lead_p"].idxmin()
num["controls_window_min_p_trait"] = kmin.replace("clsa_", "")
num["controls_window_min_p_em_p"] = num[f"{kmin}_window_lead_em_p"]
num["controls_any_p_lt_1e8"] = bool((L.loc[list(CONTROLS), "n_p_lt_1e8"] > 0).any())

# ---------------------------------------------------------------- controls at the ten strongest CLSA ethylmalonate variants
em = D["clsa_ethylmalonate"].sort_values(["p", "pos"]).head(10)
t10 = []
for _, r in em.iterrows():
    up, dn = (r.ea, r.oa) if r.beta > 0 else (r.oa, r.ea)      # ethylmalonate-raising allele first
    row = {"rsid": r.rsid, "pos": int(r.pos), "raising_allele": up, "z_ethylmalonate": abs(r.z)}
    for k in list(CONTROLS) + [x for x in ETHYLMALONATE if x != "clsa_ethylmalonate"]:
        a = at(D[k], int(r.pos), up, dn)
        row[k] = a["z"] if a else np.nan
    t10.append(row)
t10 = pd.DataFrame(t10)
t10.to_csv(RESULTS / "locus_top10_controls.tsv", sep="\t", index=False, float_format="%.4g")
num["top10_controls_max_abs_z"] = round(float(t10[list(CONTROLS)].abs().max().max()), 2)
num["top10_controls_n_missing"] = int(t10[list(CONTROLS)].isna().sum().sum())
num["top10_em_z_min"] = round(float(t10.z_ethylmalonate.min()), 2)

# ---------------------------------------------------------------- Fig. 1A data: CLSA window, ethylmalonate and controls
reg = []
for k in ["clsa_ethylmalonate"] + list(CONTROLS):
    d = D[k][["pos", "p"]].copy()
    d.insert(0, "trait", "ethylmalonate" if k == "clsa_ethylmalonate" else CONTROLS[k])
    reg.append(d)
reg = pd.concat(reg).sort_values(["trait", "pos", "p"])
reg.to_csv(RESULTS / "clsa_region.tsv", sep="\t", index=False, float_format="%.4g")

# ---------------------------------------------------------------- positive control: other ethylmalonate loci
def strongest(d):
    """Row with the smallest P; P values at the floor of double precision (5e-324) tie, so ties go to the larger |z|."""
    return d.loc[d.assign(_neg_abs_z=-d.z.abs()).sort_values(["p", "_neg_abs_z"], kind="mergesort").index[0]]


other = []
for locus, gene in (("acads", "ACADS"), ("echdc1", "ECHDC1")):
    em_l = load_gwas(f"clsa_ethylmalonate_{locus}")
    r = strongest(em_l)
    up, dn = (r.ea, r.oa) if r.beta > 0 else (r.oa, r.ea)
    row = {"locus": gene, "rsid": r.rsid, "pos": int(r.pos), "chrom": r.chrom, "raising_allele": up,
           "z_ethylmalonate": abs(r.z), "p_ethylmalonate": r.p}
    for k in CONTROLS:
        a = at(load_gwas(f"{k}_{locus}"), int(r.pos), up, dn)
        row[k] = a["z"] if a else np.nan
        row[k + "_p"] = a["p"] if a else np.nan
    other.append(row)
    if locus == "acads":
        kn = load_gwas("knight_plasma_ethylmalonate_acads")
        rk = strongest(kn)
        num["acads_knight_plasma_lead_rsid"] = rk.rsid
        num["acads_knight_plasma_lead_abs_z"] = round(abs(rk.z), 1)
idx_row = {"locus": "LYPLAL1", "rsid": "rs12080335", "pos": POS, "chrom": "1", "raising_allele": EA,
           "z_ethylmalonate": em_z, "p_ethylmalonate": num["clsa_ethylmalonate_p"]}
for k in CONTROLS:
    idx_row[k] = ctrl_z[k]
    idx_row[k + "_p"] = idx.set_index("file").loc[k, "p"]
other.append(idx_row)
other = pd.DataFrame(other)
other.to_csv(RESULTS / "locus_other_loci.tsv", sep="\t", index=False, float_format="%.4g")
for _, r in other.iterrows():
    g = r.locus.lower()
    if g == "lyplal1":
        continue
    num[f"{g}_lead_rsid"] = r.rsid
    num[f"{g}_em_abs_z"] = round(r.z_ethylmalonate, 1)
    num[f"{g}_em_p"] = float(f"{r.p_ethylmalonate:.2g}")
    for k in CONTROLS:
        num[f"{g}_{k}_z"] = round(r[k], 1)
        num[f"{g}_{k}_p"] = float(f"{r[k + '_p']:.2g}")
    num[f"{g}_controls_max_abs_z"] = round(float(np.nanmax(np.abs(r[list(CONTROLS)].astype(float)))), 1)

dump(num, "numbers_01.json")
print(idx[["file", "beta", "se", "z", "p", "eaf_C", "n"]].to_string(index=False))
print(leads.to_string(index=False))
print(t10.round(2).to_string(index=False))
print(other.round(3).to_string(index=False))
