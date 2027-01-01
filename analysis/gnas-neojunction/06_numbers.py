#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (rounded as displayed), from results/ only."""
import json

import polars as pl

from gnas import HERE, RES

rd = lambda name: pl.read_csv(RES / name, separator="\t")
pct = lambda x, d=1: round(100 * float(x), d)
N = {}


def row(df, col, val):
    r = df.filter(pl.col(col) == val)
    if r.height != 1:
        raise SystemExit(f"expected one row with {col} == {val}")
    return r.row(0, named=True)


# ---------------- per-group usage in prostate, liver, glioblastoma, and normal tissue ----------------
cc = rd("card_checks.tsv")
N["card"] = {r["group"]: dict(n=r["n"], n_ge2=r["n_ge2"], n_depth1k=r["n_depth1k"],
                              median_pct=pct(r["median_usage"], 3), median_pct4=pct(r["median_usage"], 4))
             for r in cc.iter_rows(named=True)}

# ---------------- pan-cohort usage ----------------
ps = rd("pan_summary.tsv")
N["pan"] = {}
for r in ps.iter_rows(named=True):
    N["pan"][r["set"]] = dict(n=r["n"], n_depth1k=r["n_depth1k"], median_pct=pct(r["median_usage"], 3),
                              q75_pct=pct(r["q75"], 3), frac_ge_0p1pct=pct(r["frac_ge_0p1pct"], 1),
                              frac_ge_0p1pct_2=pct(r["frac_ge_0p1pct"], 2), n_ge_0p5pct=r["n_ge_0p5pct"],
                              n_ge_1pct=r["n_ge_1pct"], max_pct=pct(r["max_usage"], 2),
                              frac_zero=pct(r["frac_zero"], 0), pooled_pct=pct(r["pooled_usage"], 3),
                              median_depth=int(r["median_depth"]), n_nj_ge10=r["n_nj_ge10"])
p0 = ps.row(0, named=True)
N["tissues"] = dict(prad_median_pct=pct(p0["prad_median"], 3), gtex_tissues_ge_prad=p0["gtex_tissues_ge_prad"],
                    gtex_tissues=p0["gtex_tissues"], gtex_tissues_median0=p0["gtex_tissues_median0"],
                    tcga_cohorts=p0["tcga_cohorts"])
bt, bc = rd("usage_by_tissue.tsv"), rd("usage_by_cohort.tsv")
bt1, bc1 = bt.filter(pl.col("n_depth1k") > 0), bc.filter(pl.col("n_depth1k") > 0)
N["tissues"].update(gtex_tissue_median_max_pct=pct(bt1["median_usage"].max(), 3),
                    tcga_cohort_median_min_pct=pct(bc1["median_usage"].min(), 3),
                    tcga_cohort_median_max_pct=pct(bc1["median_usage"].max(), 3))
rb = rd("ratio_bootstrap.tsv").row(0, named=True)
N["ratio"] = dict(median_ratio=round(rb["value"], 2), lo95=round(rb["lo95"], 2), hi95=round(rb["hi95"], 2),
                  pooled_ratio=round(rb["pooled_ratio"], 2))

# ---------------- Kwok et al.'s per-sample rule ----------------
kr = rd("kwok_rule.tsv")
N["kwok"] = {r["set"]: dict(n=r["n"], n_pos=r["n_pos"], pct=pct(r["frac"], 2), hi95_pct=pct(r["hi95"], 2),
                            n_nj_ge10=r["n_nj_ge10"], n_nj_ge2=r["n_nj_ge2"],
                            max_usage_depth20_pct=pct(r["max_usage_depth20"], 2))
             for r in kr.iter_rows(named=True)}
k12 = rd("kwok12_per_cohort.tsv")
k12c = k12.filter(pl.col("study") != "Glioma_purity60")
N["kwok12"] = dict(n_cohorts=k12c.height, n_min=int(k12c["n"].min()), n_max=int(k12c["n"].max()),
                   max_frac_kwok_pct=pct(k12c["frac_kwok"].max(), 1),
                   gbm=dict(n=row(k12, "study", "GBM")["n"], n_nj_ge10=row(k12, "study", "GBM")["n_nj_ge10"]),
                   max_frac_nj_ge10_pct=pct(k12c["frac_nj_ge10"].max(), 1),
                   per_cohort={r["study"]: dict(n=r["n"], n_kwok=r["n_kwok"], n_nj_ge10=r["n_nj_ge10"])
                               for r in k12.iter_rows(named=True)})
pos = rd("positives.tsv")
coad = pos.filter((pl.col("source") == "TCGA") & pl.col("kwok_rule")).row(0, named=True)
gtx = pos.filter((pl.col("source") == "GTEx") & pl.col("kwok_rule")).row(0, named=True)
N["positive_libraries"] = dict(tcga=dict(group=coad["group"], nj=coad["nj"], depth=coad["depth"],
                                         usage_pct=pct(coad["usage"], 1)),
                               gtex=dict(group=gtx["group"], nj=gtx["nj"], depth=gtx["depth"],
                                         usage_pct=pct(gtx["usage"], 2)))
db = rd("depth_bins.tsv")
N["depth_bins"] = {f'{r["set"]}_{r["depth_bin"]}': dict(n=r["n"], n_nj_ge10=r["n_nj_ge10"],
                                                         median_pct=None if r["median_usage"] is None else pct(r["median_usage"], 3),
                                                         n_ge_1pct=r["n_ge_1pct"]) for r in db.iter_rows(named=True)}
rl = rd("read_length.tsv")
N["read_length"] = {f'{r["set"]}_{r["read_length"]}': dict(n=r["n"], n_depth1k=r["n_depth1k"],
                                                            median_pct=pct(r["median_usage"], 3),
                                                            pooled_pct=pct(r["pooled_usage"], 3), n_kwok=r["n_kwok"])
                    for r in rl.iter_rows(named=True)}

# ---------------- paired tests ----------------
sg = rd("paired_signs.tsv")
N["paired_signs"] = {r["study"]: dict(pairs=r["pairs"], higher=r["higher"], lower=r["lower"], tied=r["tied"],
                                      sign_p=round(r["sign_p"], 2)) for r in sg.iter_rows(named=True)}
ob, sp = rd("paired_observed.tsv"), rd("paired_spike2x.tsv")
missed = sorted(sp.filter(~pl.col("tumour_biased"))["study"].to_list())
N["paired"] = dict(n_projects=ob.height, pairs_min=int(ob["pairs"].min()), pairs_max=int(ob["pairs"].max()),
                   n_tumour_biased=int(ob["tumour_biased"].sum()), min_q=round(float(ob["q"].min()), 2),
                   n_lt30_pairs=int((ob["pairs"] < 30).sum()),
                   spike_detected=int(sp["tumour_biased"].sum()), spike_pct=pct(sp["tumour_biased"].mean(), 0),
                   spike_missed=";".join(missed), power_bar_pct=80)

# ---------------- positive control and comparator ----------------
ec = rd("egfrviii_control.tsv")
N["egfrviii"] = {f'{r["junction"]}_{r["set"]}': dict(n=r["n"], n_pos=r["n_pos"], pct=pct(r["frac"], 1),
                                                     lo95_pct=pct(r["lo95"], 1), hi95_pct=pct(r["hi95"], 1),
                                                     junction_reads=r["junction_reads"], depth_reads=r["depth_reads"])
                for r in ec.iter_rows(named=True)}
rr = rd("rpl22_kwok_rule.tsv")
N["rpl22"] = {r["set"]: dict(n=r["n"], n_pos=r["n_pos"], pct=pct(r["frac"], 2)) for r in rr.iter_rows(named=True)}

# ---------------- identity, annotation, UniProt ----------------
pj = rd("peptide_junctions.tsv")
N["peptide"] = dict(n_junctions=pj.height, n_transcripts_scanned=int(pj["n_transcripts_scanned"][0]),
                    n_variants_scanned=int(pj["n_variants_scanned"][0]), locus=pj["peptide_locus"][0],
                    max_shift_nt=12)
ah = rd("annotation_history.tsv")
N["gencode"] = {str(r["gencode_release"]): dict(n_with_shifted_intron=r["n_with_shifted_intron"],
                                                 transcripts=r["transcripts_with_shifted_intron"], names=r["names"],
                                                 tsl=r["tsl"]) for r in ah.iter_rows(named=True)}
uv = rd("uniprot_versions.tsv")
N["uniprot"] = {f'v{r["entry_version"]}': dict(sequence_version=r["sequence_version"], first_release=r["first_release"],
                                                first_release_date=r["first_release_date"], length=r["length"],
                                                contains_peptide=r["contains_peptide"])
                for r in uv.iter_rows(named=True)}
u0 = uv.row(0, named=True)
N["uniprot"]["entry"] = dict(entry_type=u0["entry_type"], proteomes=u0["proteomes"], ensembl=u0["ensembl_transcript"],
                             last_sequence_update=u0["last_sequence_update"], peptide_start=u0["peptide_start_current"],
                             current_entry_version=u0["current_entry_version"])
npr = rd("nj_protein.tsv").filter(pl.col("mane_select")).row(0, named=True)
N["nj_protein_mane"] = dict(transcript=npr["transcript"], name=npr["name"], ref_len=npr["ref_len"],
                            nj_len=npr["nj_len"], shared_prefix=npr["shared_prefix"],
                            residues_replaced=npr["ref_len"] - npr["shared_prefix"],
                            new_residues=len(npr["frameshift_tail"]), tail=npr["frameshift_tail"])

# read totals over all libraries (Fig. 2): from the per-library counts summarised in results/read_totals.tsv
rt = rd("read_totals.tsv")
N["read_totals"] = {f'{r["source"]}_{r["junction"]}': r["reads"] for r in rt.iter_rows(named=True)}
N["read_totals"]["tcga_share_from_main_donor_pct"] = pct(
    row(rt.filter(pl.col("source") == "TCGA"), "junction", "acc_nj_main")["reads"]
    / row(rt.filter(pl.col("source") == "TCGA"), "junction", "acc_nj_all")["reads"], 1)

N["parameters"] = dict(min_local_reads=1000, kwok_tcga_min_nj=10, kwok_tcga_min_depth=20, kwok_gtex_min_nj=2,
                       kwok_gtex_min_depth=10, kwok_freq_pct=1, public_psr_pct=10, bootstrap=2000, seed=139)
(HERE / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print("wrote numbers.json with", len(N), "sections")
