"""Collect every number shown on the page into numbers.json (rounded and derived values computed here)."""
import json

import numpy as np
import pandas as pd

from common import HERE, RES


def r(x, d=4):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else round(float(x), d)


A = pd.read_csv(RES / "assemblies.tsv", sep="\t").set_index("assembly")
MU = pd.read_csv(RES / "mustelids.tsv", sep="\t")
F = pd.read_csv(RES / "flag_list.tsv", sep="\t")
C = pd.read_csv(RES / "concordance.tsv", sep="\t")
M = pd.read_csv(RES / "mutation_types.tsv", sep="\t").set_index("assembly")
FE = pd.read_csv(RES / "ferret_summary.tsv", sep="\t").iloc[0]
RS = pd.read_csv(RES / "refseq_check.tsv", sep="\t")
G = pd.read_csv(RES / "gismo.tsv", sep="\t").set_index("assembly_name")

out = {}
out["toga"] = dict(n_assemblies=len(A), n_families=int(A.family.nunique()), n_refseq_twins=int(A.refseq_twin.sum()),
                   refseq_twins=sorted(A.index[A.refseq_twin]))
pc = A.loc["HLmusPut1"]
ref_all = A[(A.family == "Mustelidae") & (A.species_key != pc.species_key)]   # other species' assemblies (baseline)
others = MU[MU.assembly.isin(ref_all.index)]
out["polecat"] = dict(L=int(pc.L), I=int(pc.I), UL=int(pc.UL), intact_frac=r(pc.intact_frac, 3),
                      intact_pct=r(100 * pc.intact_frac, 1), contig_n50=int(pc.n50), contig_n50_mb=r(pc.n50 / 1e6, 2),
                      accession=pc.accession, inflation_all=r(pc.infl_all, 3), inflation_best=r(pc.infl_best, 3),
                      n_ref_all=int(pc.n_ref_all), n_ref_best=int(pc.n_ref_best), median_L_others=r(ref_all.L.median(), 1))
out["mustelids"] = dict(n_assemblies=len(MU), n_other_assemblies=len(others), other_L_min=int(others.L.min()),
                        other_L_max=int(others.L.max()), other_intact_pct_min=r(100 * others.intact_frac.min(), 1),
                        other_intact_pct_max=r(100 * others.intact_frac.max(), 1))
for a, k in [("HLmusFur2", "ferret"), ("HLmusErm1", "ermine"), ("HLneoVis1", "mink")]:
    out[k] = dict(L=int(A.at[a, "L"]), I=int(A.at[a, "I"]), contig_n50=int(A.at[a, "n50"]),
                  contig_n50_mb=r(A.at[a, "n50"] / 1e6, 1), accession=A.at[a, "accession"],
                  intact_pct=r(100 * A.at[a, "intact_frac"], 1))
out["n50_ratio_ferret_polecat"] = r(A.at["HLmusFur2", "n50"] / pc.n50, 1)

out["flags"] = {}
for how in ["all", "best"]:
    f = F[F.baseline == how]
    out["flags"][how] = dict(n=len(f), n_other=int((f.assembly != "HLmusPut1").sum()), n_in_gismo=int(f.in_gismo.sum()),
                             n_species_highest_n50=int(f.species_highest_n50.sum()),
                             n_primates=int(f.family.isin(["Hominidae", "Hylobatidae", "Cercopithecidae", "Pitheciidae",
                                                            "Lorisidae", "Atelidae", "Cebidae", "Callitrichidae"]).sum()),
                             polecat_rank=int(f.sort_values("inflation", ascending=False).assembly.tolist().index("HLmusPut1") + 1),
                             in_gismo=sorted(f.loc[f.in_gismo, "assembly"]))

# loss counts and intact shares of the flagged great-ape assemblies in GISMO's input (all-assembly baseline)
fa = F[(F.baseline == "all") & F.assembly.isin(["gorGor6", "ponAbe3"])].set_index("assembly")
out["flags"]["great_apes"] = {a: dict(L=int(fa.at[a, "L"]), intact_pct=r(100 * fa.at[a, "intact_frac"], 1))
                              for a in fa.index}
out["flags"]["great_apes_min_intact_pct_floor"] = int(min(100 * fa["intact_frac"]))

out["concordance"] = {}
for x in C.itertuples(index=False):
    out["concordance"][f"{x.test}_vs_{x.other}"] = dict(
        test_L=int(x.test_L), test_L_I_in_other=int(x.test_L_I_in_other), f=r(x.f), f_pct=r(100 * x.f, 1),
        other_L=int(x.other_L), other_L_I_in_test=int(x.other_L_I_in_test), r=r(x.r), r_pct=r(100 * x.r, 1),
        excess=r(x.excess), f_I_or_PI_pct=r(100 * x.f_I_or_PI, 1), test_L_L_in_other=int(x.test_L_L_in_other),
        test_L_UL_in_other=int(x.test_L_UL_in_other), test_I=int(x.test_I), test_I_I_in_other=int(x.test_I_I_in_other),
        control_pct=r(100 * x.f_control, 1))
out["concordance"]["polecat_L_I_in_ferret_and_ermine"] = int(C.polecat_L_I_in_ferret_and_ermine.iloc[0])
out["concordance"]["polecat_L_I_in_ferret_and_ermine_pct"] = r(100 * C.polecat_L_I_in_ferret_and_ermine.iloc[0] / pc.L, 1)

out["mutations"] = {a: {c: int(M.at[a, c]) for c in M.columns} for a in M.index}
out["mutations"]["ratio_1bp_del_polecat_ferret"] = r(M.at["HLmusPut1", "FS_DEL_1bp"] / M.at["HLmusFur2", "FS_DEL_1bp"], 1)
out["mutations"]["ratio_1bp_del_polecat_ermine"] = r(M.at["HLmusPut1", "FS_DEL_1bp"] / M.at["HLmusErm1", "FS_DEL_1bp"], 1)
out["mutations"]["excess_1bp_del_vs_ferret"] = int(M.at["HLmusPut1", "FS_DEL_1bp"] - M.at["HLmusFur2", "FS_DEL_1bp"])

out["alignment"] = dict(n_loss_genes=int(FE.n_loss_genes), n_without_mane=int(pc.L - FE.n_loss_genes),
                        n_loss_intact=int(FE.n_loss_intact), loss_intact_pct=r(100 * FE.loss_intact_frac, 1),
                        loss_intact_no_floor_pct=r(100 * FE.loss_intact_no_floor, 1), n_controls=int(FE.n_controls),
                        control_intact_pct=r(100 * FE.control_intact, 1),
                        control_intact_floor_pct=r(100 * FE.control_intact_floor, 1), identity_floor=r(FE.identity_floor),
                        excess_first_rule=r(FE.excess_first_rule, 3), excess_consistent=r(FE.excess_consistent, 3),
                        intact_also_toga_I_pct=r(100 * FE.intact_also_toga_I, 1),
                        loss_frameshift_or_stop=int(FE.loss_frameshift_or_stop), loss_partial=int(FE.loss_partial),
                        loss_no_hit=int(FE.loss_no_hit))

rs = {}
for x in RS.itertuples(index=False):
    rs.setdefault(x.assembly, {})[x.toga_class] = dict(n_calls=int(x.n_calls), n_found=int(x.n_found), intact=int(x.intact),
                                                       intact_pct=r(100 * x.intact_frac_all, 1),
                                                       intact_found_pct=r(100 * x.intact_frac_found, 1))
out["refseq"] = rs

out["gismo"] = dict(n_species=int(G.n_species_in_input.iloc[0]),
                    polecat=dict(intact=int(G.at["HLmusPut1", "Intact"]), uncertain=int(G.at["HLmusPut1", "uncertain_loss"]),
                                 lost=int(G.at["HLmusPut1", "lost"])),
                    ferret=dict(intact=int(G.at["HLmusFur2", "Intact"]), lost=int(G.at["HLmusFur2", "lost"])),
                    ermine=dict(intact=int(G.at["HLmusErm1", "Intact"]), lost=int(G.at["HLmusErm1", "lost"])))
out["gismo"]["lost_ratio_polecat_ferret"] = r(out["gismo"]["polecat"]["lost"] / out["gismo"]["ferret"]["lost"], 1)

with open(HERE / "numbers.json", "w") as fh:
    json.dump(out, fh, indent=1, sort_keys=True)
    fh.write("\n")
print(json.dumps({k: out[k] for k in ["polecat", "mustelids", "flags", "alignment"]}, indent=1))
