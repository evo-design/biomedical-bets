"""Summarise the Open Targets colocalisations of the nine 17p13.2 acisoga / N-acetylisoputreanine credible sets with
molecular QTLs (expression, splicing, transcript usage; bulk tissue and single cell): for each set and gene, the highest
colocalisation posterior (H4) and the highest eCAVIAR CLPP, and the direction of the SLC52A1 colocalisations.
Writes results/coloc_matrix_clpp.tsv, results/coloc_matrix_h4.tsv, results/slc52a1_partners.tsv and
results/coloc_summary.json.
"""
import json

import pandas as pd

from common import RES

c = pd.read_csv(RES / "ot_coloc.tsv", sep="\t")
cs = pd.read_csv(RES / "ot_credsets.tsv", sep="\t").set_index("id")
mem = pd.read_csv(RES / "ot_members.tsv", sep="\t")
q = c[c.partner_symbol.notna() & c.partner_type.isin(["eqtl", "sqtl", "tuqtl", "sceqtl", "pqtl"])].copy()

order = ["GCST90245097", "GCST90199962", "GCST90139482", "GCST90245554", "GCST90200195", "GCST90103083", "GCST90139526",
         "GCST90243619"]
cs["order"] = cs.studyId.map({s: i for i, s in enumerate(order)})
cs = cs.sort_values(["order", "leadVariantId"])
# Shown genes: SLC52A1 and every other gene whose best CLPP reaches 0.05 in at least one set (by that maximum).
best = q.groupby("partner_symbol").clpp.max().drop("SLC52A1")
genes = ["SLC52A1"] + list(best[best >= 0.05].sort_values(ascending=False).index)
mats = {}
for col in ("clpp", "h4"):
    t = q.groupby(["metab_locus", "partner_symbol"])[col].max().unstack()
    t = t.reindex(index=cs.index)
    mats[col] = t
    for name, cols in ((f"coloc_matrix_{col}.tsv", genes), (f"coloc_matrix_{col}_all_genes.tsv", list(t.columns))):
        out = t[cols].copy()
        out.insert(0, "lead", cs.leadVariantId)
        out.insert(0, "trait", cs.traitFromSource)
        out.insert(0, "study", cs.studyId)
        out.to_csv(RES / name, sep="\t", float_format="%.4f")

clpp = mats["clpp"]
top = clpp.idxmax(axis=1)
other = clpp.drop(columns="SLC52A1")
s = q[q.partner_symbol == "SLC52A1"].copy()
s["label"] = s.partner_study.str.replace(r"^qts\d+_qtd\d+_", "", regex=True).str.replace(r"_ensg\d+.*$", "", regex=True)
s.sort_values(["metab_locus", "clpp"], ascending=[True, False]).to_csv(RES / "slc52a1_partners.tsv", sep="\t", index=False)

main = cs.index[(cs.studyId == "GCST90245097")][0]
sm = s[s.metab_locus == main]
gtex = sm[sm.label == "gtex_v10_ge_colon_transverse"].iloc[0]
ent = sm[sm.label == "ibdverse_ge_enterocyte_top_villus"].iloc[0]
col_ = sm[sm.label.str.startswith("ibdverse_ge_colonocyte_caecam7")].iloc[0]
gob = sm[sm.label.str.startswith("ibdverse_ge_ileum_goblet")].sort_values("h4", ascending=False).iloc[0]
shin_camta = cs.index[(cs.studyId == "GCST90243619") & (cs.leadVariantId == "17_4988661_G_A")][0]
shin_main = cs.index[(cs.studyId == "GCST90243619") & (cs.leadVariantId == "17_5027076_G_C")][0]
metsim = cs.index[(cs.studyId == "GCST90139482")][0]
rs = mem[mem.variantId == "17_5033603_C_T"].merge(cs[["studyId", "traitFromSource"]], left_on="credibleSetId",
                                                  right_index=True)
lead_main = cs.loc[main]
summary = dict(
    n_sets=len(cs), n_studies=int(cs.studyId.nunique()),
    n_sets_slc52a1_top_clpp=int((top == "SLC52A1").sum()),
    main=dict(study=lead_main.studyId, n=int(lead_main.nSamples), lead=lead_main.leadVariantId,
              beta=float(lead_main.lead_reportedBeta),
              p=float(f"{lead_main.lead_pValueMantissa}e{int(lead_main.lead_pValueExponent)}"),
              pip=float(lead_main.lead_posteriorProbability), n_variants=int(lead_main.n_variants),
              max_other_clpp=float(other.loc[main].max()), max_other_gene=str(other.loc[main].idxmax())),
    gtex_colon=dict(h4=float(gtex.h4), clpp=float(gtex.clpp), lead=gtex.partner_lead),
    enterocyte=dict(h4=float(ent.h4), clpp=float(ent.clpp)), colonocyte=dict(h4=float(col_.h4)),
    ileal_goblet=dict(h4=float(gob.h4)),
    slc52a1_h4_gt_0_9=int((s.h4 > 0.9).sum()),
    slc52a1_h4_gt_0_9_signed=int(((s.h4 > 0.9) & s.beta_ratio_sign.notna()).sum()),
    slc52a1_h4_gt_0_9_concordant=int(((s.h4 > 0.9) & (s.beta_ratio_sign > 0)).sum()),
    slc52a1_h4_gt_0_9_discordant=int(((s.h4 > 0.9) & (s.beta_ratio_sign < 0)).sum()),
    shin_camta=dict(lead=cs.loc[shin_camta, "leadVariantId"], beta=float(cs.loc[shin_camta, "lead_reportedBeta"]),
                    camta2_clpp=float(clpp.loc[shin_camta, "CAMTA2"]), slc52a1_clpp=float(clpp.loc[shin_camta, "SLC52A1"])),
    shin_main=dict(slc52a1_clpp=float(clpp.loc[shin_main, "SLC52A1"]), max_other=float(other.loc[shin_main].max()),
                   max_other_gene=str(other.loc[shin_main].idxmax())),
    metsim=dict(lead=cs.loc[metsim, "leadVariantId"], beta=float(cs.loc[metsim, "lead_reportedBeta"]),
                p=float(f"{cs.loc[metsim, 'lead_pValueMantissa']}e{int(cs.loc[metsim, 'lead_pValueExponent'])}"),
                slc52a1_clpp=float(clpp.loc[metsim, "SLC52A1"]), max_other=float(other.loc[metsim].max()),
                max_other_gene=str(other.loc[metsim].idxmax())),
    x12688=dict(lead=cs.loc[cs.studyId == "GCST90245554", "leadVariantId"].iloc[0],
                beta=float(cs.loc[cs.studyId == "GCST90245554", "lead_reportedBeta"].iloc[0]),
                pip=float(cs.loc[cs.studyId == "GCST90245554", "lead_posteriorProbability"].iloc[0])),
    rs2304445_pip={f"{r.studyId}": float(r.posteriorProbability) for r in rs.itertuples()},
    rs2304445_in_main_set=bool(((mem.credibleSetId == main) & (mem.variantId == "17_5033603_C_T")).any()),
    l2g_main=cs.loc[main, "l2g_top4"],
    shown_genes=genes, n_genes_with_coloc=int(len(best) + 1),
)
json.dump(summary, open(RES / "coloc_summary.json", "w"), indent=1, sort_keys=True)
print(json.dumps(summary, indent=1, sort_keys=True))
