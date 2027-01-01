"""Step 01: 6-bromotryptophan associations of the chromosome 14 and 22 variants, variant consequences, and the
two-variant analysis of the chromosome 14 signal.

1. Effects of the four variants (common.VARIANTS) in CLSA, GCKD and Knight ADRC plasma, aligned to the minor allele.
2. Consequences on MANE Select transcripts (Ensembl VEP; SIFT and PolyPhen as returned by VEP).
3. Two-variant analysis in each cohort with r from 1000 Genomes phase 3 Europeans (Ensembl): the z expected at one
   variant if only the other were causal (r x z_other), and the conditional z of each variant given the other,
   z_1|2 = (z_1 - r z_2) / sqrt(1 - r^2), which holds for summary statistics from one sample. The minor alleles are in
   coupling phase (r > 0): with minor allele frequencies near 3%, repulsion phase would bound r2 below 0.01.
   Sensitivity: r2 from 0.60 to 0.90.

Writes results/lookups.tsv, results/conditional.tsv, results/vep.tsv and results/numbers_01.json.
"""
import math

import numpy as np
import pandas as pd

from common import COHORTS, DEL14, DL, LEAD14, LEAD22, PROXY14, VARIANTS, at, dump, load_gwas, read_json, RESULTS

num = {}
# ------------------------------------------------------------------ 1. look-ups
rows = []
for stem, (label, acc, n) in COHORTS.items():
    g = {c: load_gwas(stem, c) for c in ("14", "22")}
    for rs, v in VARIANTS.items():
        r = at(g[v["chrom"]], v["pos"], v["ea"], v["oa"])
        if r is None:
            print(f"WARNING {label}: no record for {rs}")
            continue
        if isinstance(r["rsid"], str) and r["rsid"].startswith("rs") and r["rsid"] != rs:
            raise SystemExit(f"{label} {rs}: file rsid {r['rsid']}")
        rows.append({"cohort": label, "accession": acc, "rsid": rs, "effect_allele": v["ea"], "beta": r["beta"],
                     "se": r["se"], "z": r["z"], "p": r["p"], "eaf": r["eaf"]})
lk = pd.DataFrame(rows)
lk.to_csv(RESULTS / "lookups.tsv", sep="\t", index=False, float_format="%.6g")
L = lk.set_index(["cohort", "rsid"])
key = {"CLSA": "clsa", "GCKD": "gckd", "Knight ADRC": "knight"}
for (c, rs), r in L.iterrows():
    num[f"z_{key[c]}_{rs}"] = round(float(r.z), 2)
    num[f"p_{key[c]}_{rs}"] = float(f"{r.p:.2g}")
    num[f"beta_{key[c]}_{rs}"] = round(float(r.beta), 3)
    num[f"eaf_{key[c]}_{rs}"] = round(float(r.eaf), 3) if pd.notna(r.eaf) else None
# the lead outranks both ERO1A-side variants in every cohort where they are present
lead_wins = []
for c in key:
    zl = abs(L.loc[(c, LEAD14), "z"])
    others = [abs(L.loc[(c, rs), "z"]) for rs in (PROXY14, DEL14) if (c, rs) in L.index]
    lead_wins.append(all(zl > o for o in others))
num["n_cohorts_lead_strongest"] = int(sum(lead_wins))
for stem, (label, acc, n) in COHORTS.items():
    num[f"n_{stem}"] = n   # sample size in the GWAS Catalog record
num["n_total_three_cohorts"] = sum(v[2] for v in COHORTS.values())
# The Knight ADRC extract is the only one with a per-variant sample size; record the n analyzed at the lead variant
kn = pd.read_csv(DL / "gwas" / "knight_chr14.tsv.gz", sep="\t", usecols=["rsid", "n"], dtype={"rsid": str})
kn = kn[kn.rsid == LEAD14]
if len(kn) != 1:
    raise SystemExit(f"Knight ADRC extract: {len(kn)} rows for {LEAD14}")
num["n_knight_analyzed_lead"] = int(kn.n.iloc[0])
# Scale check: for a trait with SD s, SE(beta) ~ s / sqrt(2 p (1 - p) n), so s ~ SE x sqrt(2 p (1 - p) n). In CLSA this
# is close to 1 at all four variants, i.e. per-allele effects are in SD units (used for "per SD" in the MR step).
sds = []
for rs in VARIANTS:
    r = L.loc[("CLSA", rs)]
    sds.append(r.se * math.sqrt(2 * r.eaf * (1 - r.eaf) * COHORTS["clsa"][2]))
num["clsa_implied_sd_min"], num["clsa_implied_sd_max"] = round(min(sds), 2), round(max(sds), 2)
num["n_cohorts"] = len(key)

# ------------------------------------------------------------------ 2. consequences (VEP, MANE Select)
vep_rows = []
for v in read_json(DL / "ensembl" / "vep.json"):
    for t in v.get("transcript_consequences", []):
        if t.get("mane_select"):
            vep_rows.append({"rsid": v["id"], "allele_string": v.get("allele_string"), "gene": t.get("gene_symbol"),
                             "transcript": t.get("transcript_id"), "mane": t.get("mane_select"),
                             "allele": t.get("variant_allele"), "consequence": ",".join(t.get("consequence_terms", [])),
                             "amino_acids": t.get("amino_acids"), "protein_pos": t.get("protein_start"),
                             "sift": t.get("sift_prediction"), "sift_score": t.get("sift_score"),
                             "polyphen": t.get("polyphen_prediction"), "polyphen_score": t.get("polyphen_score"),
                             "distance": t.get("distance")})
vep = pd.DataFrame(vep_rows).sort_values(["rsid", "gene", "allele"])
vep.to_csv(RESULTS / "vep.tsv", sep="\t", index=False)
m = vep[(vep.rsid == LEAD14) & (vep.gene == "TXNDC16")]
if not (m.consequence.str.contains("missense_variant").all() and len(m) == 2):
    raise SystemExit("rs117463339 is not a TXNDC16 MANE missense variant for both alternative alleles")
c = m[m.allele == "C"].iloc[0]
num["lead_missense_C"] = f"A{int(c.protein_pos)}G" if c.amino_acids == "A/G" else c.amino_acids
num["lead_protein_pos"] = int(c.protein_pos)
num["lead_sift_C"] = c.sift
num["lead_polyphen_C"] = c.polyphen
num["lead_polyphen_score_C"] = float(c.polyphen_score)
num["lead_mane"] = c.mane
d = vep[(vep.rsid == DEL14) & (vep.gene == "ERO1A")]
num["deletion_consequence"] = d.consequence.iloc[0] if len(d) else None
f = vep[(vep.rsid == LEAD22) & (vep.gene == "FOXRED2")]
num["foxred2_variant_consequence"] = f.consequence.iloc[0] if len(f) else None
num["foxred2_variant_distance_bp"] = int(f.distance.iloc[0]) if len(f) and pd.notna(f.distance.iloc[0]) else None

# ------------------------------------------------------------------ 3. two-variant analysis
def r2_of(a, b):
    d = read_json(DL / "ensembl" / f"ld_{a}_{b}.json")
    if len(d) != 1 or d[0]["population_name"] != "1000GENOMES:phase_3:EUR":
        raise SystemExit(f"unexpected LD record {a} {b}: {d}")
    return float(d[0]["r2"]), float(d[0]["d_prime"])


r2_lp, dp_lp = r2_of(LEAD14, PROXY14)
r2_pd, dp_pd = r2_of(PROXY14, DEL14)
r2_ld, dp_ld = r2_of(LEAD14, DEL14)
num.update({"r2_lead_proxy": round(r2_lp, 3), "dprime_lead_proxy": round(dp_lp, 2), "r2_proxy_deletion": round(r2_pd, 3),
            "r2_lead_deletion": round(r2_ld, 3)})
cond = []
for grid_r2 in [round(x, 2) for x in np.arange(0.60, 0.901, 0.05)] + [r2_lp]:
    r = math.sqrt(grid_r2)
    for c in key:
        zl, zp = float(L.loc[(c, LEAD14), "z"]), float(L.loc[(c, PROXY14), "z"])
        cond.append({"cohort": c, "r2": grid_r2, "is_ensembl_r2": grid_r2 == r2_lp, "z_lead": zl, "z_proxy": zp,
                     "expected_proxy_if_lead_causal": r * zl, "expected_lead_if_proxy_causal": r * zp,
                     "z_lead_given_proxy": (zl - r * zp) / math.sqrt(1 - grid_r2),
                     "z_proxy_given_lead": (zp - r * zl) / math.sqrt(1 - grid_r2)})
cond = pd.DataFrame(cond)
cond.to_csv(RESULTS / "conditional.tsv", sep="\t", index=False, float_format="%.4f")
E = cond[cond.is_ensembl_r2].set_index("cohort")
for c in key:
    k = key[c]
    num[f"expected_proxy_if_lead_{k}"] = round(float(E.loc[c, "expected_proxy_if_lead_causal"]), 2)
    num[f"expected_lead_if_proxy_{k}"] = round(float(E.loc[c, "expected_lead_if_proxy_causal"]), 2)
    num[f"zcond_lead_given_proxy_{k}"] = round(float(E.loc[c, "z_lead_given_proxy"]), 1)
    num[f"zcond_proxy_given_lead_{k}"] = round(float(E.loc[c, "z_proxy_given_lead"]), 1)
S = cond[(~cond.is_ensembl_r2) & (cond.cohort == "CLSA")]
num["sens_r2_min"], num["sens_r2_max"] = float(S.r2.min()), float(S.r2.max())
num["sens_clsa_zcond_lead_min"] = round(float(S.z_lead_given_proxy.abs().min()), 1)
num["sens_clsa_zcond_lead_max"] = round(float(S.z_lead_given_proxy.abs().max()), 1)
num["sens_clsa_zcond_proxy_absmax"] = round(float(S.z_proxy_given_lead.abs().max()), 1)
num["sens_clsa_zcond_proxy_min"] = round(float(S.z_proxy_given_lead.min()), 1)
num["sens_clsa_zcond_proxy_max"] = round(float(S.z_proxy_given_lead.max()), 1)

# ------------------------------------------------------------------ 4. other variants near the lead
# (a) variants in LD with the lead (r2 >= 0.5, 1000 Genomes EUR) and whether any changes a protein (MANE Select)
PROT = ("missense_variant", "stop_gained", "stop_lost", "start_lost", "frameshift_variant", "inframe_insertion",
        "inframe_deletion", "splice_acceptor_variant", "splice_donor_variant", "protein_altering_variant")
ldw = read_json(DL / "ensembl" / "ld_window_rs117463339.json")
r2map = {r["variation2"]: float(r["r2"]) for r in ldw}
part = []
for v in read_json(DL / "ensembl" / "vep_ld_partners.json"):
    if v["id"] == LEAD14:
        continue
    mane = [t for t in v.get("transcript_consequences", []) if t.get("mane_select")]
    prot = sorted({t["gene_symbol"] for t in mane if set(t.get("consequence_terms", [])) & set(PROT)})
    genes = sorted({t["gene_symbol"] for t in mane})
    part.append({"rsid": v["id"], "r2_with_lead": r2map.get(v["id"]), "most_severe": v.get("most_severe_consequence"),
                 "mane_genes": ",".join(genes), "protein_altering_in": ",".join(prot)})
part = pd.DataFrame(part).sort_values(["r2_with_lead", "rsid"], ascending=[False, True])
part.to_csv(RESULTS / "ld_partners_lead.tsv", sep="\t", index=False)
num["ld_partners_n_r2_0.5"] = len(part)
num["ld_partners_n_r2_0.8"] = int((part.r2_with_lead >= 0.8).sum())
num["ld_partners_n_protein_altering"] = int((part.protein_altering_in != "").sum())
# (b) the strongest CLSA variants near the lead, with consequences
g14 = load_gwas("clsa", "14")
p0 = VARIANTS[LEAD14]["pos"]
top = g14[(g14.pos >= p0 - 250_000) & (g14.pos <= p0 + 250_000)].sort_values(["logp", "pos"], ascending=[False, True]).head(3)
csq = {v["id"]: v.get("most_severe_consequence") for v in read_json(DL / "ensembl" / "vep_ld_partners.json")}
for i, r in enumerate(top.itertuples(), 1):
    num[f"clsa_top{i}_rsid"] = r.rsid
    num[f"clsa_top{i}_p"] = float(f"{r.p:.2g}")
    num[f"clsa_top{i}_logp"] = round(float(r.logp), 1)
    num[f"clsa_top{i}_r2_with_lead"] = 1.0 if r.rsid == LEAD14 else r2map.get(r.rsid)
    num[f"clsa_top{i}_consequence"] = csq.get(r.rsid)
if top.iloc[0].rsid != LEAD14:
    print(f"WARNING: the CLSA lead in the window is {top.iloc[0].rsid}, not {LEAD14}")
# in each cohort: is the lead the strongest variant within +-250 kb, and by how much over the runner-up?
n_top = 0
for stem, c in (("clsa", "CLSA"), ("gckd", "GCKD"), ("knight", "Knight ADRC")):
    gc = load_gwas(stem, "14")
    w = gc[(gc.pos >= p0 - 250_000) & (gc.pos <= p0 + 250_000)].sort_values(["logp", "pos"], ascending=[False, True])
    n_top += int(w.iloc[0].rsid == LEAD14)
    num[f"top_variant_{key[c]}"] = w.iloc[0].rsid
    num[f"runnerup_variant_{key[c]}"] = w.iloc[1].rsid
    num[f"runnerup_p_{key[c]}"] = float(f"{w.iloc[1].p:.2g}")
    num[f"n_variants_window_{key[c]}"] = len(w)
num["n_cohorts_lead_top_in_window"] = n_top
# (c) the strongest common variant (EAF 0.05-0.95): a second signal? two-variant conditional with the lead
cv = pd.read_csv(DL / "ensembl" / "ld_lead_common.tsv", sep="\t").iloc[0]
num["common_rsid"], num["common_r2_lead"], num["common_dprime_lead"] = cv.rsid, round(float(cv.r2_lead), 3), round(float(cv.dprime_lead), 2)
rows_c = []
for c in key:
    gc = load_gwas({"CLSA": "clsa", "GCKD": "gckd", "Knight ADRC": "knight"}[c], "14")
    hit = gc[gc.pos == int(cv.pos)]
    rl = at(gc, VARIANTS[LEAD14]["pos"], "C", "G")
    if len(hit) != 1 or rl is None:
        print(f"WARNING {c}: common variant or lead missing")
        continue
    h = hit.iloc[0]
    # align to the allele that lowers 6-BrTrp in CLSA (the minor allele, coupled with the lead's minor allele)
    rows_c.append({"cohort": c, "rsid": cv.rsid, "ea": h.ea, "z": h.z, "eaf": h.eaf, "z_lead": rl["z"]})
cc = pd.DataFrame(rows_c)
ea_c = cc[cc.cohort == "CLSA"].ea.iloc[0]
cc["z"] = np.where(cc.ea == ea_c, cc.z, -cc.z)
r = math.sqrt(float(cv.r2_lead))
cc["z_common_given_lead"] = (cc.z - r * cc.z_lead) / math.sqrt(1 - r ** 2)
cc.to_csv(RESULTS / "common_signal.tsv", sep="\t", index=False, float_format="%.4f")
for x in cc.itertuples():
    k = key[x.cohort]
    num[f"common_z_{k}"] = round(float(x.z), 2)
    num[f"common_zcond_{k}"] = round(float(x.z_common_given_lead), 1)
num["common_eaf_clsa"] = round(float(cc[cc.cohort == "CLSA"].eaf.iloc[0]), 2)
num["common_pos"] = int(cv.pos)

# ------------------------------------------------------------------ 5. gene track for the figures
gt_rows = []
for c, rs in (("14", LEAD14), ("22", LEAD22)):
    p0 = VARIANTS[rs]["pos"]
    for g in read_json(DL / "ensembl" / f"genes_{c}.json"):
        if g.get("biotype") == "protein_coding" and g["end"] >= p0 - 250_000 and g["start"] <= p0 + 250_000:
            gt_rows.append({"chrom": c, "gene": g.get("external_name"), "gene_id": g["gene_id"], "start": g["start"],
                            "end": g["end"], "strand": g["strand"]})
gw = pd.DataFrame(gt_rows).sort_values(["chrom", "start"])
gw.to_csv(RESULTS / "genes_window.tsv", sep="\t", index=False)
tx = gw[gw.gene == "TXNDC16"].iloc[0]
num["common_within_txndc16"] = bool(tx.start <= int(cv.pos) <= tx.end)
num["lead_within_txndc16"] = bool(tx.start <= VARIANTS[LEAD14]["pos"] <= tx.end)

dump(num, "numbers_01.json")
print(lk.to_string())
print(E.to_string())
