"""Step 5: collect the numbers shown on the page into numbers.json (reads results/ only)."""
import json

import pandas as pd

from common import HERE, MU, RES, load_json

R = lambda n: pd.read_csv(RES / n, sep="\t")  # noqa: E731
anc = R("gnomad_by_ancestry.tsv").set_index("group")
hwe = R("hwe.tsv").set_index("set")
prot = R("protein_products.tsv").set_index("transcript")
facts = load_json(RES / "variant_facts.json")
tp = R("trio_parents.tsv")
fh = R("trio_founders_hwe.tsv").set_index("superpop")
pan = R("panukb_2405.tsv").set_index("group")
fg = R("finngen.tsv").set_index("endpoint")
tis = R("hpa_tissue.tsv")
sc = R("hpa_single_cell.tsv")

num = {
    "gnomad": {
        "eas_exome_af": anc.at["eas", "exome_af"], "eas_exome_ac": int(anc.at["eas", "exome_ac"]),
        "eas_exome_an": int(anc.at["eas", "exome_an"]), "eas_genome_af": anc.at["eas", "genome_af"],
        "eas_joint_af": anc.at["eas", "joint_af"], "eas_joint_hom": int(anc.at["eas", "joint_hom"]),
        "eas_joint_hom_xy": int(anc.at["eas", "joint_hom_xy"]),
        "eas_hom_freq": anc.at["eas", "joint_hom"] / (anc.at["eas", "joint_an"] / 2),
        "eas_people": int(anc.at["eas", "joint_an"] / 2),
        "overall_joint_af": facts["overall_joint_af"], "overall_exome_an": facts["overall_exome_an"],
        "joint_hom_xy_all": facts["hom_xy_joint"], "joint_hom_xx_all": facts["hom_xx_joint"],
        "af_by_group": anc.joint_af.round(6).to_dict(),
        "hom_by_group": anc.joint_hom.astype(int).to_dict(),
    },
    "hwe": {k: {"hom_obs": int(r.hom_obs), "hom_exp": r.hom_exp, "p": r.chi2_p} for k, r in hwe.iterrows()},
    "protein": {
        "ref_len": int(prot.at["ENST00000640449", "ref_len"]), "alt_ref_len": int(prot.at["ENST00000646476", "ref_len"]),
        "mut_len": int(prot.at["ENST00000640449", "mut_len"]), "native_aa": int(prot.at["ENST00000640449", "native_aa"]),
        "frameshift_aa": int(prot.at["ENST00000640449", "frameshift_aa"]),
        "first_met": int(prot.at["ENST00000640449", "first_met_after_stop"]),
        "reinit_len": int(prot.at["ENST00000640449", "reinit_len"]),
        "reinit_pct": prot.at["ENST00000640449", "reinit_pct"],
        "tm": facts["uniprot_tm"], "tm_in_mutant": facts["tm_in_mutant"], "ptc_to_junction_nt": facts["ptc_to_junction_nt"], "tm_in_reinit": facts["tm_in_reinit"],
        "uniprot_pe": int(facts["uniprot_pe"].split(":")[0]), "ancestral": facts["ancestral_allele"],
    },
    "trios": {f"{r.superpop}|{r.role}": {"n": int(r.n_parents), "hom_obs": int(r.hom_obs), "hom_exp": r.hom_exp,
                                          "p0_sterile": r.p0_sterile, "children": int(r.children_of_hom),
                                          "children_carrying": int(r.children_carrying),
                                          "fisher_p": None if pd.isna(r.fisher_p_father_vs_mother)
                                          else r.fisher_p_father_vs_mother}
              for r in tp.itertuples() if r.superpop in ("EAS", "ALL")},
    "founders_eas": {"n": int(fh.at["EAS", "n"]), "hom": int(fh.at["EAS", "n2"]), "hom_exp": fh.at["EAS", "hom_exp"],
                     "af": fh.at["EAS", "af"]},
    "panukb": {g: {"af": pan.at[g, "af"], "beta": pan.at[g, "beta"], "se": pan.at[g, "se"],
                   "lo95": pan.at[g, "lo95"], "hi95": pan.at[g, "hi95"],
                   "pred": [pan.at[g, f"pred_sterile_mu{m}"] for m in MU],
                   "z": [pan.at[g, f"z_from_sterile_mu{m}"] for m in MU],
                   "hom_effect_lo95": pan.at[g, "hom_effect_lo95"],
                   "hom_effect_lo95_pct": pan.at[g, "hom_effect_lo95_pct_of_mu"]} for g in ("EAS", "EUR", "meta")},
    "finngen": {k: {"beta": r.beta, "se": r.se, "p": r.p, "af": r.af} for k, r in fg.iterrows()},
    "hpa": {"testis_ntpm": float(tis.iloc[0].nTPM), "tissues_gt0": int((tis.nTPM > 0).sum()), "n_tissues": len(tis),
            "single_cell": {r["Cell type"]: float(r.nCPM) for _, r in sc.head(3).iterrows()}},
}
json.dump(num, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True, default=float)
print(json.dumps(num, indent=1, default=float)[:3000])
