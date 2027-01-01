"""Step 8: collect every number shown on the page into numbers.json (reads results/ only)."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import HERE, RES  # noqa: E402

N = {}
H = pd.read_csv(RES / "homozygotes.tsv", sep="\t").fillna({"note": ""}).set_index("cohort")
N["homozygotes"] = {c: {k: (v.item() if hasattr(v, "item") else v) for k, v in H.loc[c].items()} for c in H.index}
FB = pd.read_csv(RES / "finngen_batches.tsv", sep="\t").iloc[0]
N["finngen_batches"] = {k: (v.item() if hasattr(v, "item") else v) for k, v in FB.items()}
N["finngen_batches"].update({"af_min_pct": 100 * FB.af_min, "af_max_pct": 100 * FB.af_max,
                             "within_over_pooled_pct": 100 * (FB.within_over_pooled - 1)})

I = pd.read_csv(RES / "impc_viability.tsv", sep="\t").set_index("genotype")
r = I.iloc[0]
N["impc"] = {"total": int(r.total), "wt": int(I.loc["wild type", "observed"]), "het": int(I.loc["heterozygous", "observed"]),
             "hom": int(I.loc["homozygous", "observed"]), "expected_hom": float(I.loc["homozygous", "expected"]),
             "expected_het": float(I.loc["heterozygous", "expected"]), "females": int(r.females),
             "female_hom": int(r.female_hom), "p_hom": float(r.p_hom_le_obs), "wt_fraction_nonhom": float(r.wt_fraction_nonhom),
             "p_wt_vs_third": float(r.p_wt_vs_third), "hom_over_expected": float(I.loc["homozygous", "observed"] /
                                                                                  I.loc["homozygous", "expected"]),
             "outcome": r.outcome, "allele": r.allele, "center": r.center}

G = pd.read_csv(RES / "gnomad_fbxw8_hc_plof.tsv", sep="\t")
N["gnomad_gene"] = {"n_hc_plof": int(len(G)), "n_hc_plof_with_carriers": int((G.ac > 0).sum()), "n_with_hom": int((G.hom > 0).sum()), "total_hom": int(G.hom.sum()),
                    "loeuf": float(G.gene_oe_lof_upper.iloc[0]), "oe_lof": float(G.gene_oe_lof.iloc[0]),
                    "obs_lof": int(G.gene_obs_lof.iloc[0]), "exp_lof": float(G.gene_exp_lof.iloc[0])}
# share of all high-confidence pLoF alleles in gnomAD v4.1 (exomes + genomes) carried by the frameshift
fs_ac = int(G.loc[G.variant_id == "12-117010390-CGT-C", "ac"].sum())
N["gnomad_gene"].update({"frameshift_ac": fs_ac, "total_hc_plof_ac": int(G.ac.sum()),
                         "frameshift_share_hc_plof_ac": fs_ac / int(G.ac.sum()),
                         "frameshift_share_hc_plof_ac_pct": round(100 * fs_ac / int(G.ac.sum()))})

V = pd.read_csv(RES / "gnomad_variant_consequences.tsv", sep="\t")
N["gnomad_variant"] = {"n_transcripts": int(len(V)), "n_hc": int((V.lof == "HC").sum()),
                       "n_hc_no_flags": int(((V.lof == "HC") & V.lof_flags.isna()).sum()),
                       "hgvsp_mane": V[V.is_mane_select].hgvsp.iloc[0], "hgvsc_mane": V[V.is_mane_select].hgvsc.iloc[0]}

B = pd.read_csv(RES / "genebass_fbxw8_plof.tsv", sep="\t")
b = B.dropna(subset=["Pvalue_Burden"])
N["genebass"] = {"n_tests": int(len(b)), "min_p_burden": float(b.Pvalue_Burden.min()),
                 "n_p_below_005": int((b.Pvalue_Burden < 0.05).sum()), "expected_below_005": 0.05 * len(b),
                 "selected": {lab: {"p_burden": float(x.Pvalue_Burden), "beta": float(x.BETA_Burden)}
                              for lab, x in b[b.label.fillna("") != ""].set_index("label").iterrows()}}

E = pd.read_csv(RES / "ensembl_transcripts.tsv", sep="\t")
pc = E[E.biotype == "protein_coding"]
m = pc[pc.canonical]
N["transcripts"] = {"canonical": m.transcript.iloc[0], "canonical_exons": int(m.n_exons.iloc[0]),
                    "canonical_exon_with_variant": int(m.exon_with_variant.iloc[0]),
                    "exon_length": int(m.exon_length.iloc[0]), "n_protein_coding": int(len(pc)),
                    "skipping": pc[pc.exon_with_variant == 0][["transcript", "protein_length"]].to_dict("records")}

with open(HERE / "numbers.json", "w") as f:
    json.dump(N, f, indent=1, sort_keys=True, default=lambda o: o.item())
print(json.dumps(N, indent=1, sort_keys=True, default=lambda o: o.item()))
