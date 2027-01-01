#!/usr/bin/env python3
"""Apply the census filters to the GTEx entry-junction table and summarise genes, events, and calibration.

Filters (applied in order; counts are genes with >=1 passing event):
  F1  entry junction from a canonical donor into an eligible intron, canonical acceptor motif, >=20 GTEx samples
  F2  one-sided: entry reads >= 10 x (exit reads within the putative terminal exon + 1)
  F3  3'-end support: PolyASite 2.0 or PolyA_DB v3 site downstream of X (<=5 kb, before the canonical acceptor),
      and X >= 500 nt from the canonical acceptor (to exclude alternative 3' splice sites of the next exon)
  F4  usage >= 5% in at least one GTEx tissue (pooled; testis and cultured cells excluded)
  F5  acceptor not inside an Alu element
  F6  not driven by post-mortem ischaemia or RNA degradation: pooled usage in the lowest-ischaemia quartile and in the
      highest-RIN quartile of the top tissue each >= 0.5 x usage in that tissue, and neither Spearman rho(usage,
      ischaemic time) > 0.3 nor rho(usage, RIN) < -0.3 at p < 1e-3
"""
import json
import numpy as np, pandas as pd
from common import *

c = pd.read_csv(RES / "junction_candidates.tsv", sep="\t")
hi3 = pd.read_csv(RES / "hi3_genes.tsv", sep="\t")
genes = set(hi3.loc[hi3.canonical_protein_coding, "gene"])
c = c[c.gene.isin(genes)].copy()
pe = pd.read_csv(RES / "gencode_poison_exons.tsv", sep="\t")
iso = pd.read_csv(RES / "gencode_ipa_ale_isoforms.tsv", sep="\t")

c["F1"] = c.acc_canonical
c["F2"] = c.F1 & (c.asym >= 10)
c["F3"] = c.F2 & (c.polyasite_hit | c.polyadb_hit) & (c.dist_to_can_acceptor >= 500)
c["F4"] = c.F3 & (c.top_psi >= 0.05)
c["F5"] = c.F4 & ~c.alu_acceptor
isch_bad = ((c.isch_rho > 0.3) & (c.isch_p < 1e-3)) | ((c.rin_rho < -0.3) & (c.rin_p < 1e-3))
low_ok = (c.lowq_psi >= 0.5 * c.top_psi) & (c.highrin_psi >= 0.5 * c.top_psi)
c["F6"] = c.F5 & low_ok & ~isch_bad
c["flag_dominant"] = c.top_psi > 0.8          # canonical isoform is the minor one in the top tissue
c["flag_pas_close"] = c[["polyasite_dist", "polyadb_dist"]].min(axis=1) < 100   # terminal exon implausibly short
c.to_csv(RES / "junction_candidates_filtered.tsv", sep="\t", index=False)

num = {"census_hi3_genes": len(genes)}
for f in ["F1", "F2", "F3", "F4", "F5", "F6"]:
    num[f"census_{f}_genes"] = int(c.loc[c[f], "gene"].nunique())
    num[f"census_{f}_events"] = int(c[f].sum())
fin = c[c.F6].copy()
num["census_F4_alu_removed_events"] = int((c.F4 & c.alu_acceptor).sum())
num["census_F5_isch_removed_events"] = int((c.F5 & ~(low_ok & ~isch_bad)).sum())
num["final_events_flag_dominant"] = int(fin.flag_dominant.sum())
num["final_events_flag_pas_close"] = int(fin.flag_pas_close.sum())
num["final_events_gencode_annotated_ALE"] = int(fin.gencode_ALE_start.sum())
num["final_events_unannotated"] = int((~fin.gencode_ALE_start).sum())
num["final_events_polyasite_strong"] = int((fin.polyasite_nprot >= 2).sum())
num["final_events_polyadb"] = int(fin.polyadb_hit.sum())
num["final_events_both_resources"] = int((fin.polyasite_hit & fin.polyadb_hit).sum())
num["final_events_median_top_psi"] = round(float(fin.top_psi.median()), 3)
num["final_events_psi_ge_10pct"] = int((fin.top_psi >= 0.10).sum())
num["final_genes_psi_ge_10pct"] = int(fin.loc[fin.top_psi >= 0.10, "gene"].nunique())
num["final_events_median_lost_frac"] = round(float(fin.lost_frac.median()), 3)
pe_genes = set(pe.gene)
fg = set(fin.gene)
num["final_genes_without_gencode_PE"] = int(len(fg - pe_genes))
num["final_genes_frac_without_gencode_PE"] = round(len(fg - pe_genes) / max(1, len(fg)), 3)

# calibration 1: annotated ALE starts versus annotated poison-exon acceptors among entry junctions (F1)
f1 = c[c.F1]
a_ale = f1[f1.gencode_ALE_start]
a_pe = f1[f1.gencode_PE_acceptor]
num["calib_annotated_ALE_entries"] = int(len(a_ale))
num["calib_annotated_ALE_onesided_frac"] = round(float((a_ale.asym >= 10).mean()), 3)
num["calib_annotated_PE_entries"] = int(len(a_pe))
num["calib_annotated_PE_onesided_frac"] = round(float((a_pe.asym >= 10).mean()), 3)
num["calib_annotated_ALE_median_asym"] = round(float(a_ale.asym.median()), 1)
num["calib_annotated_PE_median_asym"] = round(float(a_pe.asym.median()), 2)
# calibration 2: of GENCODE spliced ALEs from a canonical donor with a PAS-supported 3' end, how many are recovered (F3)
ga = iso[(iso.kind == "spliced_ALE") & (iso.donor_is_canonical == True) & (iso.polyasite_any | iso.polyadb_any) & iso.gene.isin(genes)].copy()
ga["X"] = np.where(ga.strand == "+", ga.last_exon_start, ga.last_exon_end)
ga = ga.drop_duplicates(["gene", "X"])
key = set(zip(c.gene, c.acceptor_X))
key3 = set(zip(c.loc[c.F3, "gene"], c.loc[c.F3, "acceptor_X"]))
num["calib_gencode_ALE_pas_supported"] = int(len(ga))
num["calib_gencode_ALE_detected_20samples"] = int(sum((g, x) in key for g, x in zip(ga.gene, ga.X)))
num["calib_gencode_ALE_pass_F3"] = int(sum((g, x) in key3 for g, x in zip(ga.gene, ga.X)))

# Alu rate among one-sided PAS-supported events versus annotated poison-exon acceptors
num["alu_rate_F3_events"] = round(float(c.loc[c.F3, "alu_acceptor"].mean()), 3)
num["alu_rate_PE_acceptor_entries"] = round(float(a_pe.alu_acceptor.mean()), 3)

json.dump(num, open(RES / "numbers_06.json", "w"), indent=1)
print(json.dumps(num, indent=1))
cols = ["event", "lost_frac", "gencode_ALE_start", "n_samples", "entry_reads", "exit_reads_window", "asym", "top_tissue", "top_psi",
        "lowq_psi", "isch_rho", "highrin_psi", "rin_rho", "flag_dominant", "flag_pas_close", "psi_testis", "psi_fibroblast", "psi_lcl", "polyasite_nprot", "polyasite_dist", "polyadb_dist", "polyasite_signal"]
fin.sort_values("top_psi", ascending=False)[cols].to_csv(RES / "final_events.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(fin.sort_values("top_psi", ascending=False)[cols].to_string())
print("\nRemoved at F6:")
print(c[c.F5 & ~c.F6].sort_values("top_psi", ascending=False)[cols].to_string())
