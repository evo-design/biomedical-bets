#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (from results/structure.json, results/tcga_gtex.json and
results/sra.json), with the derived values computed here."""
import json

from sema import HERE, MET, NERVE, RES, dump

st = json.load(open(RES / "structure.json"))
tg = json.load(open(RES / "tcga_gtex.json"))
sra = json.load(open(RES / "sra.json"))

h = tg["headline"]
cm, cn = tg["counts_met"], tg["counts_nerve"]
w = tg["window"]
dep = tg["depth"]
G = __import__("pandas").read_csv(RES / "groups.tsv", sep="\t")
PS = __import__("pandas").read_csv(RES / "persample_tcga_gtex.tsv.gz", sep="\t", usecols=["grp", "J1"])
bins = {b["bin"]: b for b in __import__("pandas").read_csv(RES / "depth_bins.tsv", sep="\t").to_dict("records")}

derived = dict(
    residues_insert_to_tm=st["transmembrane"][0][0] - st["replaced_ref_first"],
    frac_met_J1_ge5=cm["J1_ge5"] / cm["n"], frac_nerve_J1_ge5=cn["J1_ge5"] / cn["n"],
    frac_met_J1_ge2=cm["J1_ge2"] / cm["n"], frac_nerve_J1_ge2=cn["J1_ge2"] / cn["n"],
    frac_met_informative=cm["n_inf"] / cm["n"], frac_nerve_informative=cn["n_inf"] / cn["n"],
    frac_met_usage_ge10=cm["usage_ge10"] / cm["n_inf"], frac_nerve_usage_ge10=cn["usage_ge10"] / cn["n_inf"],
    met_over_nerve_local_depth=dep["local_median_met"] / dep["local_median_nerve"],
    bin20_met=bins["20-49"], bin20_nerve_frac=bins["20-49"]["nerve_frac"], bin20_met_frac=bins["20-49"]["met_frac"],
    bin50_met=bins["50-99"],
    cord_over_met_inc=tg["atlas"]["GTEx|Brain - Spinal cord (cervical c-1)"]["inc_per_M_jx_mean"]
    / tg["atlas"]["TCGA|SKCM|Metastatic"]["inc_per_M_jx_mean"],
    J1_ratio_median=w["tibial nerve_median"]["junction_ratio"], SEMA6A_ratio_median=w["tibial nerve_median"]["SEMA6A_ratio"],
    ror_median=w["tibial nerve_median"]["junction_over_total"], ror_mean=w["tibial nerve_mean"]["junction_over_total"],
    PMEL_ratio_median=w["tibial nerve_median"]["PMEL_ratio"],
    J1_ratio_mean=w["tibial nerve_mean"]["junction_ratio"], SEMA6A_ratio_mean=w["tibial nerve_mean"]["SEMA6A_ratio"],
    skin_sp_ror_mean=w["skin suprapubic_mean"]["junction_over_total"], skin_ll_ror_mean=w["skin lower leg_mean"]["junction_over_total"],
    cord_J1_ratio_median=w["spinal cord_median"]["junction_ratio"],
    usage_ratio=h["usage"]["nerve_over_met"], usage_ratio_lo=h["usage"]["nerve_over_met_lo"],
    usage_ratio_hi=h["usage"]["nerve_over_met_hi"],
    mate_len_met=tg["normaliser"]["met"]["read_length"] / 2, mate_len_nerve=tg["normaliser"]["nerve"]["read_length"] / 2,
    gtex_tissues_ninf50=int(((G.grp.str.startswith("GTEx|")) & (G.n_inf >= 50)).sum()),
    gtex_top_usage_ninf50=G[(G.grp.str.startswith("GTEx|")) & (G.n_inf >= 50)].sort_values("usage_median").iloc[-1].grp,
    gtex_second_usage_ninf50=float(G[(G.grp.str.startswith("GTEx|")) & (G.n_inf >= 50)].usage_median.sort_values().iloc[-2]),
    frac_nerve_J1_zero=float((PS[PS.grp == NERVE].J1 == 0).mean()),
    frac_met_J1_zero=float((PS[PS.grp == MET].J1 == 0).mean()),
    tpm_skin_range=[tg["gtex_tpm"]["Skin - Not Sun Exposed (Suprapubic)"], tg["gtex_tpm"]["Skin - Sun Exposed (Lower leg)"]],
)
out = dict(structure={k: st[k] for k in ["exon_up", "exon_dn", "exon_up_aa", "exon_dn_aa", "cassette_len", "n_inserted",
                                         "replaced_ref_first", "net_gain", "extracellular", "transmembrane", "n_chess22_tx",
                                         "n_chess313_tx", "insert_gravy", "protein_gravy", "motifs", "inserted",
                                         "snaf_uid_active_lines"]},
           tcga_gtex={k: tg[k] for k in ["headline", "counts_met", "counts_nerve", "counts_cord", "counts_prim", "artefact",
                                         "window", "normaliser", "depth", "atlas", "atlas_rank", "gtex_tpm",
                                         "n_libraries"]},
           sra=dict(classes=sra["classes"], projects=sra["projects"], peripheral_nerve_usages=sra["peripheral_nerve_usages"],
                    peripheral_nerve_studies=sra["peripheral_nerve_studies"], n_lib_total=sra["n_lib_total"]),
           derived=derived)
dump(out, HERE / "numbers.json")
print("wrote", HERE / "numbers.json")
for k, v in derived.items():
    print(k, v)
