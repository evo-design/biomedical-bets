"""Collect every number shown on the page into numbers.json (values at full precision; the page rounds them)."""
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import HERE, RES

lv = pd.read_csv(RES / "loya_variants.tsv", sep="\t")
panel = pd.read_csv(RES / "chemokine_panel.tsv", sep="\t")
co = pd.read_csv(RES / "coloc.tsv", sep="\t")
chk = pd.read_csv(RES / "adam23_check.tsv", sep="\t")
rep = pd.read_csv(RES / "replication.tsv", sep="\t")
cs = pd.read_csv(RES / "credible_sets.tsv", sep="\t")
gt = pd.read_csv(RES / "gtex_eqtl.tsv", sep="\t")
vep = pd.read_csv(RES / "vep.tsv", sep="\t")
fen = pd.read_csv(RES / "fenland.tsv", sep="\t").iloc[0]
genes = pd.read_csv(RES / "genes.tsv", sep="\t").to_dict("records")


def eff(protein, variant):
    r = lv[(lv.protein == protein) & (lv.variant == variant)]
    assert len(r) == 1, (protein, variant)
    r = r.iloc[0]
    return {"beta": r.beta, "se": r.se, "z": r.z, "p": r.p, "eaf": r.eaf, "eaf_pct": 100 * r.eaf}


N = {}
N["ukb_n"] = int(rep[rep.cohort == "loya"].n.iloc[0])
N["ccl28"] = {v: eff("CCL28", v) for v in ["rs3732083", "rs4673345", "rs138365581", "rs141421422"]}
N["chemerin"] = {v: eff("RARRES2", v) for v in ["rs3732083", "rs4673345"]}
N["adam23"] = {v: eff("ADAM23", v) for v in ["rs3732083", "rs4673345"]}
N["cmklr1_i62s_other"] = {"CKMT1": eff("CKMT1", "rs141421422"), "RBP2": eff("RBP2", "rs141421422")}

# chemokine specificity
prot = pd.Series(sorted(panel.protein.unique()))
spec = {"n_chemokines": len(prot), "n_other_chemokines": len(prot) - 1,
        "n_CC": int(prot.str.match(r"^CCL\d+$").sum()), "n_CXC": int(prot.str.match(r"^(CXCL\d+|PF4|PPBP)$").sum())}
for v in ["rs3732083", "rs4673345", "rs141421422"]:
    s = panel[panel.variant == v].set_index("protein").z
    spec[v] = {"n_abs_z_gt2": int((s.abs() > 2).sum()), "max_abs_z_other": float(s.drop("CCL28").abs().max())}
shared = panel[panel.protein.isin(["CCL27", "CCL11", "CCL24", "CCL26", "CCL5", "CCL13", "CCL7", "CCL15"])
               & panel.variant.isin(["rs3732083", "rs4673345"])]
spec["shared_receptor_ligands_max_abs_z"] = float(shared.z.abs().max())
spec["CCL27_rs3732083_z"] = float(panel[(panel.protein == "CCL27") & (panel.variant == "rs3732083")].z.iloc[0])
N["specificity"] = spec

# ADAM23 and coloc
wide = co[(co.trait1 == "CCL28") & (co.trait2 == "ADAM23") & (co.window == "chr2:205.8-206.6 Mb")].iloc[0]
N["coloc_ccl28_adam23"] = {"PP3": wide.PP3, "PP4": wide.PP4, "nsnps": int(wide.nsnps)}
a = chk[chk.which == "ADAM23 lead"].iloc[0]
N["adam23_lead"] = {"z_adam23": a.z_adam23, "z_ccl28": a.z_ccl28}
adam23 = [g for g in genes if g["external_name"] == "ADAM23"][0]
N["adam23_distance_kb"] = (adam23["start"] - 206176329) / 1000

# replication
R = {}
for r in rep.itertuples():
    R.setdefault(r.cohort, {"n": int(r.n)})[r.variant] = {"beta": r.beta, "se": r.se, "z": r.z, "p": r.p}
    if r.sd_units:  # expected z and share only for cohorts reporting SD units (not the Knight ADRC cohort)
        R[r.cohort][r.variant].update(z_expected_ukb_effect=r.z_expected_ukb_effect,
                                      share_of_ukb_effect_pct=100 * r.share_of_ukb_effect)
N["replication"] = R
N["fenland"] = {"beta": fen.beta, "p": fen.p, "n": int(fen.n), "r2": fen.r2_with_rs3732083,
                "ukb_beta_same_allele": fen.ukb_beta_same_allele}

# fine-mapping
def cs_row(lead, rsid):
    s = cs[cs.set_lead == lead]
    r = s[s.rsid == rsid].iloc[0]
    return {"pip": r.pip, "set_size": int(r.set_size)}


N["finemap"] = {"I307V": cs_row("2_206176329_T_C", "rs3732083"), "S124G": cs_row("2_206164016_C_T", "rs138365581"),
                "S124G_set_lead_pip": cs_row("2_206164016_C_T", "rs187851871")["pip"],
                "I62S": cs_row("12_108287518_ATGAG_A", "rs141421422"),
                "second_signal": cs_row("2_206217980_T_C", "rs76854079"),
                "second_signal_r2_rs4673345": float(pd.read_csv(RES / "ld_second_signal.tsv", sep="\t").r2.iloc[0]),
                "release": str(cs.release.iloc[0])}

# GTEx v10
g4 = gt[(gt.variant == "rs4673345") & (gt.gene == "CMKLR2")]
g3 = gt[(gt.variant == "rs3732083") & (gt.gene == "CMKLR2")]
nd = gt[(gt.variant == "rs3732083") & (gt.gene == "NDUFS1")]
N["gtex"] = {"rs4673345_gpr1_n_tissues": len(g4), "rs4673345_gpr1_nes_min": g4.nes.min(),
             "rs4673345_gpr1_nes_max": g4.nes.max(), "rs3732083_gpr1_n_tissues": len(g3),
             "rs3732083_gpr1_thyroid_nes": float(g3[g3.tissue == "Thyroid"].nes.iloc[0]),
             "rs3732083_ndufs1_n_tissues": len(nd)}

# VEP
v1 = vep[vep.variant == "rs138365581"].iloc[0]
v2 = vep[vep.variant == "rs3732083"].iloc[0]
N["vep"] = {"S124G_sift": v1.sift_score, "S124G_polyphen": v1.polyphen_score, "I307V_sift": v2.sift_score,
            "I307V_polyphen": v2.polyphen_score}

# constants shown in figure captions
N["window_mb"] = {"start": 205.8, "end": 206.6}

with open(HERE / "numbers.json", "w") as f:
    json.dump(N, f, indent=1, sort_keys=True)
    f.write("\n")
print("numbers.json written")
