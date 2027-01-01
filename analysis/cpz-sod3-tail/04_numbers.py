"""Collect every number shown on the cpz-sod3-tail page into numbers.json (rounded as displayed)."""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import HERE, read_tsv  # noqa: E402


def r(x, k):
    return float(round(float(x), k))


def sig(x, k=2):
    """Round to k significant figures (for P values)."""
    return float(f"{float(x):.{k - 1}e}")


N = {}
L = read_tsv("lookups.tsv").set_index(["accession", "snp"])
lead = L.loc[("GCST90470706", "rs3796735")]
s2 = L.loc[("GCST90470706", "rs3103067")]
N["ukbppp"] = {"n": int(lead.n), "lead_beta": r(lead.beta, 3), "lead_beta_abs": r(-lead.beta, 3), "lead_se": r(lead.se, 4),
               "lead_p": sig(lead.p, 1), "lead_eaf": r(lead.eaf, 2), "lead_eaf_pct": r(100 * lead.eaf, 0),
               "s2_beta": r(s2.beta, 3), "s2_p": sig(s2.p, 2), "s2_eaf": r(s2.eaf, 2)}
ld = read_tsv("ld.tsv").iloc[0]
N["ld_s1_s2"] = {"r2": r(ld.r2, 3), "n_haplotypes": int(ld.n_haplotypes)}

S = read_tsv("sod3_signals.tsv").set_index("signal")
N["finemap"] = {s: {"n_variants": int(S.loc[s, "n_variants"]), "min_p": sig(S.loc[s, "min_p"], 2),
                    "lead_eaf": r(S.loc[s, "lead_eaf"], 3), "lead_pip": r(S.loc[s, "lead_pip"], 2)}
                for s in ("S1", "S2", "S3")}
N["finemap"]["n_samples"] = int(S.loc["S1", "nSamples"])
N["finemap"]["S3"]["lead_maf_pct"] = r(100 * min(S.loc["S3", "lead_eaf"], 1 - S.loc["S3", "lead_eaf"]), 1)

sp = read_tsv("specificity.tsv").iloc[0]
N["specificity"] = {"n_proteins_window": int(sp.n_proteins_window), "n_loya_protein_studies": int(sp.n_loya_protein_studies),
                    "n_trans_lead_positions": int(sp.n_trans_lead_positions), "null_n": int(sp.null_n),
                    "null_median": r(sp.null_median, 0), "null_pct_eq1": r(100 * sp.null_frac_eq1, 1),
                    "null_pct_ge5": r(100 * sp.null_frac_ge5, 1), "window_kb": 250,
                    "null_loci_n": int(sp.null_loci_n), "null_loci_median": r(sp.null_loci_median, 0),
                    "null_loci_pct_eq1": r(100 * sp.null_loci_frac_eq1, 1),
                    "null_loci_pct_ge5": r(100 * sp.null_loci_frac_ge5, 1)}

rep = {}
for acc, key in (("GCST90453144", "ms_children"), ("GCST90162499", "qatari_somascan"), ("GCST90426436", "csf_sod3_soma1"),
                 ("GCST90427400", "csf_sod3_soma2"), ("GCST90945048", "csf_sod3_olink"), ("GCST90426728", "csf_cpz_soma"),
                 ("GCST90942032", "csf_cpz_olink"), ("GCST90240599", "plasma_cpz_soma")):
    x = L.loc[(acc, "rs3796735")]
    y = L.loc[(acc, "rs3103067")]
    rep[key] = {"n": int(x.n), "n_variant": None if np.isnan(x.n_variant) else int(x.n_variant),
                "beta": r(x.beta, 3), "se": r(x.se, 3), "p": sig(x.p, 2), "z": r(x.z, 1),
                "expected_z": r(abs(x.expected_z_ukbppp_effect), 1),
                "s2_beta": r(y.beta, 3), "s2_p": sig(y.p, 2)}
N["lookups"] = rep
csf_p = [L.loc[(a, "rs3796735")].p for a in ("GCST90426436", "GCST90427400", "GCST90945048")]
csf_ez = [abs(L.loc[(a, "rs3796735")].expected_z_ukbppp_effect) for a in ("GCST90426436", "GCST90427400", "GCST90945048")]
N["csf"] = {"min_p_sod3": r(min(csf_p), 2), "min_expected_z": r(min(csf_ez), 1), "max_expected_z": r(max(csf_ez), 1),
            "n_min": int(min(L.loc[(a, "rs3796735")].n for a in ("GCST90426436", "GCST90427400", "GCST90945048"))),
            "n_max": int(max(L.loc[(a, "rs3796735")].n for a in ("GCST90426436", "GCST90427400", "GCST90945048"))),
            # sample sizes at rs3796735 itself (the per-variant n column of the harmonised files)
            "n_variant_min": int(min(L.loc[(a, "rs3796735")].n_variant
                                     for a in ("GCST90426436", "GCST90427400", "GCST90945048"))),
            "n_variant_max": int(max(L.loc[(a, "rs3796735")].n_variant
                                     for a in ("GCST90426436", "GCST90427400", "GCST90945048")))}

C = read_tsv("coloc.tsv")
co = {}
for _, x in C.iterrows():
    k = {"GCST90240599": "plasma_cpz", "GCST90453144": "ms_children", "GCST90162499": "qatari",
         "GCST90426728": "csf_cpz_soma", "GCST90942032": "csf_cpz_olink"}[x.accession] + "_" + x.signal
    co[k] = {"H3": r(x.PP_H3, 3), "H4": r(x.PP_H4, 3), "z_corr": r(x.z_corr_strong, 2), "n_variants": int(x.n_variants)}
N["coloc"] = co

G = read_tsv("gtex_cpz_leads.tsv")
g = G.dropna(subset=["sod3_z_cpz_raising"])
conc = g[g.sod3_z_cpz_raising > 0]
N["gtex"] = {"n_tissues": int(len(G)), "n_tissues_with_sod3": int(len(g)), "n_concordant": int(len(conc)),
             "n_discordant": int(len(g) - len(conc)),
             "discordant_tissues": sorted(g[g.sod3_z_cpz_raising <= 0].tissue.tolist())}
# where the tissue leads sit: inside CPZ, or upstream of it among the signal 2 variants
genes = read_tsv("genes.tsv").set_index("symbol")
gpos = conc.variant.str.split("_").str[1].astype(int)
in_cpz = (gpos >= genes.loc["CPZ", "start"]) & (gpos <= genes.loc["CPZ", "end"])
N["gtex"]["n_concordant_in_cpz"] = int(in_cpz.sum())
N["gtex"]["n_concordant_upstream"] = int((gpos < genes.loc["CPZ", "start"]).sum())
for t, key in (("Lung", "lung"), ("Thyroid", "thyroid"), ("Spleen", "spleen"), ("Adipose_Subcutaneous", "adipose")):
    x = G[G.tissue == t].iloc[0]
    N["gtex"][key] = {"nes": r(x.abs_nes, 2), "sod3_beta": r(x.sod3_beta_cpz_raising, 3), "rsid": x.rsid}

O = read_tsv("qtl_overlap_by_gene.tsv")
ov = {}
for _, x in O.iterrows():
    ov.setdefault(x.signal, {})[x.gene] = int(x.n_sets)
N["qtl_overlap"] = ov
N["qtl_overlap"]["S1_total"] = int(sum(ov["S1"].values()))
N["qtl_overlap"]["S2_total"] = int(sum(ov["S2"].values()))
N["qtl_overlap"]["S2_n_genes"] = int(len(ov["S2"]))

T = read_tsv("sod3_coloc.tsv")
t1 = T[T.signal == "S1"]
pp = t1[t1.other_traitFromSource.str.startswith("Pulse pressure")]
N["trait_coloc"] = {"S1_pulse_pressure_max_h4": r(pp.h4.max(), 2), "S1_pulse_pressure_n": int(len(pp)),
                    "S1_fvc_h4": r(t1[t1.other_traitFromSource.str.contains("FVC")].h4.max(), 2),
                    "S1_height_h4": r(t1[t1.other_traitFromSource == "Height"].h4.max(), 2),
                    "S2_height_max_h4": r(T[(T.signal == "S2") & T.other_traitFromSource.str.contains("eight")].h4.max(), 2)}

W = read_tsv("catalog_window.tsv")
h = W[W["DISEASE/TRAIT"].str.contains("eight", case=False) & ~W["DISEASE/TRAIT"].str.contains("weight", case=False)]
N["catalog"] = {"height_min_p": sig(h.P.min(), 1), "n_assoc_window": int(len(W))}

sg = read_tsv("sod3_gene.tsv").iloc[0]
N["sod3_distance_mb"] = r(sg.distance_from_lead_mb, 1)

(HERE / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps(N, indent=1, sort_keys=True))
