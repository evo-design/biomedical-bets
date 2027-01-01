"""Collect every number shown on the page into numbers.json (reads results/ only)."""
from scipy.stats import spearmanr

from common import *  # noqa: F401,F403

N = {}

# the C1QL3 coordinates in common.py must match the fetched Ensembl model of ENST00000718439.2
ex = [tuple(int(v) for v in r) for r in pd.read_csv(RES / "c1ql3_ensembl_exons.tsv", sep="\t")[["start", "end"]].values]
if ex != [C1QL3_EX1, C1QL3_LAST] or (ex[1][1] + 1, ex[0][0] - 1) != C1QL3_INTRON:
    raise ValueError(f"C1QL3 constants in common.py do not match Ensembl ENST00000718439.2: {ex}")

# ---------------------------------------------------------------- GTEx v11 exon medians
g = pd.read_csv(RES / "gtex_exons.tsv", sep="\t")
gi = g.set_index("tissue")
nb, br = g[~g.brain], g[g.brain]
lr = np.log10(g.density_ratio_6_over_3)
lc = np.log10(g.C1QL3_TPM + 0.01)
N["gtex"] = dict(
    tissues=len(g), brain_regions=len(br), nonbrain_tissues=len(nb), exon6_length=I[1] - I[0] + 1,
    ratio_cortex=gi.loc["Brain_Cortex", "density_ratio_6_over_3"],
    ratio_caudate=gi.loc["Brain_Caudate_basal_ganglia", "density_ratio_6_over_3"],
    ratio_ba9=gi.loc["Brain_Frontal_Cortex_BA9", "density_ratio_6_over_3"],
    ratio_nonbrain_min=nb.density_ratio_6_over_3.min(), ratio_nonbrain_max=nb.density_ratio_6_over_3.max(),
    exon6_share_cortex=gi.loc["Brain_Cortex", "exon6_share_of_exon_reads"],
    pter_tpm_cortex=gi.loc["Brain_Cortex", "PTER_TPM"], pter_tpm_caudate=gi.loc["Brain_Caudate_basal_ganglia", "PTER_TPM"],
    pter_tpm_ba9=gi.loc["Brain_Frontal_Cortex_BA9", "PTER_TPM"],
    c1ql3_tpm_cortex=gi.loc["Brain_Cortex", "C1QL3_TPM"],
    c1ql3_tpm_caudate=gi.loc["Brain_Caudate_basal_ganglia", "C1QL3_TPM"],
    rho_all_tissues=spearmanr(lr, lc).correlation, p_all_tissues=spearmanr(lr, lc).pvalue,
    rho_brain=spearmanr(br.density_ratio_6_over_3, br.C1QL3_TPM).correlation,
    p_brain=spearmanr(br.density_ratio_6_over_3, br.C1QL3_TPM).pvalue)
N["gtex"]["pter_tpm_cortex_over_caudate"] = N["gtex"]["pter_tpm_cortex"] / N["gtex"]["pter_tpm_caudate"]

# ---------------------------------------------------------------- ENCODE stranded short reads
e = pd.read_csv(RES / "encode_shares.tsv", sep="\t")
dl = e[e.set.str.startswith("dlpfc")]
nbe = e[e.set == "nonbrain_adult"]
bo = e[e.set == "brain_other"].copy()
bo["c1_rel"] = np.log10((bo.c1ql3_ex1_minus_mean + 0.01) / (bo.pter345_plus_mean + 0.01))
r2 = spearmanr(bo.minus_share_I, bo.c1_rel)
N["encode"] = dict(
    experiments_total=len(e), dlpfc_experiments=len(dl), dlpfc_median=dl.minus_share_I.median(), dlpfc_min=dl.minus_share_I.min(),
    dlpfc_max=dl.minus_share_I.max(), dlpfc_minus_dominant=int((dl.minus_share_I > 0.5).sum()),
    dlpfc_first24_median=e[e.set == "dlpfc_first24"].minus_share_I.median(),
    dlpfc_next30_median=e[e.set == "dlpfc_next30"].minus_share_I.median(),
    dlpfc_pter345_plus_dominant=int((dl.minus_share_pter345 < 0.5).sum()),
    dlpfc_pter345_evaluable=int(dl.minus_share_pter345.notna().sum()),
    nonbrain_tissues=len(nbe), nonbrain_plus_dominant=int((nbe.minus_share_I < 0.5).sum()),
    nonbrain_median=nbe.minus_share_I.median(), nonbrain_max=nbe.minus_share_I.max(),
    brain_other_samples=len(bo), brain_other_rho=r2.correlation, brain_other_p=r2.pvalue,
    adult_brain_polyA=bo[bo.life == "adult"].minus_share_I.iloc[0],
    fetal_cerebellum=sorted(bo[bo.term == "cerebellum"].minus_share_I.tolist()),
    fetal_spinal_cord=sorted(bo[bo.term == "spinal cord"].minus_share_I.tolist()),
    forward_stranded_brain=sorted(bo[bo.strand_spec == "forward"].minus_share_I.tolist()))
# the pool: all released human DLPFC total RNA-seq experiments in the ENCODE portal (listing saved by fetch_data.sh,
# accessions copied to results/ by 03_encode_shares.py)
pool = set(pd.read_csv(RES / "encode_dlpfc_pool.tsv", sep="\t").accession)
if not set(dl.experiment) <= pool:
    raise ValueError(f"DLPFC experiments missing from the ENCODE listing: {sorted(set(dl.experiment) - pool)}")
N["encode"]["dlpfc_released_pool"] = len(pool)

# ---------------------------------------------------------------- long reads
L = pd.read_csv(RES / "longread_libraries.tsv", sep="\t")
ends = pd.read_csv(RES / "longread_ends.tsv", sep="\t")
cx = L[L.set == "dlpfc"]
ev = cx[cx.evaluable]
pb, ont = ev[ev.platform == "pacbio"], ev[ev.platform == "ont"]
pball = cx[cx.platform == "pacbio"]
nbl = L[L.set == "nonbrain"]
c1e = ends[(ends.set == "dlpfc") & (ends.direction == "C1QL3")].end3
if float(c1e.median()) != C1QL3_END:  # common.py's C1QL3_END is the median 3' end of C1QL3-direction reads
    raise ValueError(f"C1QL3_END {C1QL3_END} differs from the median C1QL3-direction 3' end {c1e.median()}")
N["longreads"] = dict(
    cortex_libraries=len(cx), cortex_evaluable=len(ev), pacbio_libraries=len(pball), ont_libraries=len(ont),
    median_c1ql3_share=ev.c1ql3_frac.median(), min_c1ql3_share=ev.c1ql3_frac.min(),
    pooled_c1ql3=int(ev.C1QL3_dir.sum()), pooled_pter=int(ev.PTER_dir.sum()),
    pooled_c1ql3_share=ev.C1QL3_dir.sum() / (ev.C1QL3_dir.sum() + ev.PTER_dir.sum()),
    libraries_pter_ge_30pct=int(((1 - ev.c1ql3_frac) >= 0.30).sum()),
    pacbio_evaluable=len(pb), pacbio_median=pb.c1ql3_frac.median(),
    ont_min=ont.c1ql3_frac.min(), ont_max=ont.c1ql3_frac.max(), ont_median=ont.c1ql3_frac.median(),
    ont_c1ql3=int(ont.C1QL3_dir.sum()), ont_pter=int(ont.PTER_dir.sum()),
    pacbio_reads_in_I_min=int(pball.reads_in_I.min()), pacbio_reads_in_I_max=int(pball.reads_in_I.max()),
    pacbio_c1ql3=int(pball.C1QL3_dir.sum()), pacbio_pter=int(pball.PTER_dir.sum()),
    pacbio_c1ql3_with_junction=int(pball.c1ql3_dir_with_c1ql3_junction.sum()),
    pacbio_c1ql3_with_junction_share=pball.c1ql3_dir_with_c1ql3_junction.sum() / pball.C1QL3_dir.sum(),
    pacbio_full_length_pter=int(pball.pter_full_length.sum()),
    c1ql3_ends_within_50bp=int(((c1e - C1QL3_END).abs() <= 50).sum()), c1ql3_ends_total=len(c1e),
    c1ql3_end_median=float(c1e.median()), c1ql3_end_position=C1QL3_END,
    c1ql3_ends_second_cluster=int(((c1e - 16510880).abs() <= 50).sum()),
    strand_concordance_min=L.strand_concordance.min(),
    nonbrain_libraries=len(nbl), nonbrain_pter=int(nbl.PTER_dir.sum()), nonbrain_c1ql3=int(nbl.C1QL3_dir.sum()),
    nonbrain_pter_share=nbl.PTER_dir.sum() / (nbl.PTER_dir.sum() + nbl.C1QL3_dir.sum()),
    nonbrain_full_length_pter=int(nbl.pter_full_length.sum()),
    adrenal_full_length_pter=int(nbl[nbl.file == "ENCFF791WUV"].pter_full_length.iloc[0]),
    nonbrain_tissue_types=int(nbl.tissue.nunique()))

# ---------------------------------------------------------------- recount3 GTEx junctions
S = pd.read_csv(RES / "recount3_samples.tsv", sep="\t")
DUP = pd.read_csv(RES / "recount3_duplicates.tsv", sep="\t")
P = pd.read_csv(RES / "recount3_paired.tsv", sep="\t").set_index("feature")
SP = pd.read_csv(RES / "recount3_spearman.tsv", sep="\t")
ctx = SP[SP.tissue == "Brain - Cortex"].set_index("feature")
ba9 = SP[SP.tissue == "Brain - Frontal Cortex (BA9)"].set_index("feature")
N["recount3"] = dict(
    brain_samples=len(S), brain_entries=len(S) + len(DUP), repeated_entries_removed=len(DUP),
    repeated_entries_removed_cortex=int((DUP.SMTSD == "Brain - Cortex").sum()), paired_donors=int(P.loc["PTER", "donors"]),
    pter_tpm=dict(larger=int(P.loc["PTER", "larger"]), same=int(P.loc["PTER", "same"]),
                  smaller=int(P.loc["PTER", "smaller"]), cortex_median=P.loc["PTER", "cortex_median"],
                  caudate_median=P.loc["PTER", "caudate_median"]),
    c1ql3_junction=dict(larger=int(P.loc["C1QL3_J", "larger"]), same=int(P.loc["C1QL3_J", "same"]),
                        smaller=int(P.loc["C1QL3_J", "smaller"])),
    pter_junctions=dict(larger=int(P.loc["PTER_J", "larger"]), same=int(P.loc["PTER_J", "same"]),
                        smaller=int(P.loc["PTER_J", "smaller"]), cortex_median=P.loc["PTER_J", "cortex_median"],
                        caudate_median=P.loc["PTER_J", "caudate_median"]),
    cortex_samples=int(ctx.loc["C1QL3_J", "samples"]),
    rho_cortex_c1ql3_junction=ctx.loc["C1QL3_J", "rho"], rho_cortex_pter_junctions=ctx.loc["PTER_J", "rho"],
    rho_ba9_c1ql3_junction=ba9.loc["C1QL3_J", "rho"], rho_ba9_pter_junctions=ba9.loc["PTER_J", "rho"],
    ba9_samples=int(ba9.loc["C1QL3_J", "samples"]),
    cortex_short_junction_absent=int(ctx.loc["C1QL3_J", "samples_short_J_zero"]))
# the same checks with junction reads per million mapped reads (sequencing-depth sensitivity)
DP = pd.read_csv(RES / "recount3_depth.tsv", sep="\t")
dpp = DP[DP.analysis == "paired cortex vs caudate"].set_index("feature")
dpc = DP[(DP.analysis == "Spearman with PTER TPM") & (DP.tissue == "Brain - Cortex")].set_index("feature")
dpm = DP[DP.feature == "SMMPPD"].set_index("tissue")
N["recount3"]["per_million_mapped"] = dict(
    paired_donors=int(dpp.loc["PTER_J_per_M", "n"]),
    pter_junctions=dict(larger=int(dpp.loc["PTER_J_per_M", "larger"]), same=int(dpp.loc["PTER_J_per_M", "same"]),
                        smaller=int(dpp.loc["PTER_J_per_M", "smaller"])),
    c1ql3_junction=dict(larger=int(dpp.loc["C1QL3_J_per_M", "larger"]), same=int(dpp.loc["C1QL3_J_per_M", "same"]),
                        smaller=int(dpp.loc["C1QL3_J_per_M", "smaller"])),
    cortex_samples=int(dpc.loc["C1QL3_J_per_M", "n"]),
    rho_cortex_c1ql3_junction=dpc.loc["C1QL3_J_per_M", "value"], rho_cortex_pter_junctions=dpc.loc["PTER_J_per_M", "value"],
    median_mapped_reads_millions_cortex=dpm.loc["Brain - Cortex", "value"],
    median_mapped_reads_millions_caudate=dpm.loc["Brain - Caudate (basal ganglia)", "value"])

# ---------------------------------------------------------------- 10x single-nucleus reads
t = pd.read_csv(RES / "tenx_umis.tsv", sep="\t")
tn = pd.read_csv(RES / "tenx_notes.tsv", sep="\t").set_index("item").value


def tsum(window, strand=None, cl=None):
    x = t[t.window == window]
    if strand is not None:
        x = x[x.strand == strand]
    if cl is not None:
        x = x[x.cell_class == cl]
    return int(x.umis.sum())


wm, wp = tsum("W", "-"), tsum("W", "+")
N["tenx"] = dict(
    nuclei=tsum("nuclei"), neurons=tsum("nuclei", cl="neuron"), microglia=tsum("nuclei", cl="microglia"),
    astrocytes=tsum("nuclei", cl="astrocyte"), oligodendrocytes=tsum("nuclei", cl="oligodendrocyte"),
    w_minus=wm, w_plus=wp, w_total=wm + wp, w_minus_share=wm / (wm + wp),
    w_minus_neuron=tsum("W", "-", "neuron"), w_minus_neuron_share=tsum("W", "-", "neuron") / wm,
    neuron_minus_umis_locus=int(tn["neuron_minus_umis_locus"]),
    neuron_minus_umis_tagged_pter=int(tn["neuron_minus_umis_tagged_PTER"]),
    microglia_pter_umis=int(tn["microglia_plus_umis_locus"]),
    microglia_pter_umis_5prime=int(tn["microglia_plus_umis_end_in_PTER_exon1_to_intron2"]),
    glial_w_umis=tsum("W", cl="microglia") + tsum("W", cl="astrocyte"),
    unassigned_w_umis=tsum("W", cl="unassigned"), endothelial_w_umis=tsum("W", cl="endothelial"))

# ---------------------------------------------------------------- SEA-AD single-nucleus counts
sc = pd.read_csv(RES / "seaad_class.tsv", sep="\t").set_index("Class")
ss = pd.read_csv(RES / "seaad_subclass.tsv", sep="\t").set_index("Subclass")
neur = sc.loc[["Neuronal: Glutamatergic", "Neuronal: GABAergic"]]
N["seaad"] = dict(
    donors=5, nuclei=int(sc.loc["All nuclei", "nuclei"]),
    c1ql3_neuronal_share=neur.C1QL3_umis.sum() / sc.loc["All nuclei", "C1QL3_umis"],
    pter_glutamatergic_share=sc.loc["Neuronal: Glutamatergic", "share_PTER"],
    pter_nonneuronal_share=sc.loc["Non-neuronal and Non-neural", "share_PTER"],
    pter_per_nucleus_all=sc.loc["All nuclei", "PTER_per_nucleus"],
    immune_pter_per_nucleus=ss.loc["Immune", "PTER_per_nucleus"],
    immune_pter_vs_all=ss.loc["Immune", "PTER_per_nucleus_vs_all"],
    immune_pter_per10k_vs_all=ss.loc["Immune", "PTER_per_10k_vs_all"],
    astrocyte_pter_per10k_vs_all=ss.loc["Astrocyte", "PTER_per_10k_vs_all"],
    astrocyte_pter_vs_all=ss.loc["Astrocyte", "PTER_per_nucleus_vs_all"],
    oligodendrocyte_pter_vs_all=ss.loc["Oligodendrocyte", "PTER_per_nucleus_vs_all"],
    vlmc_pter_vs_all=ss.loc["VLMC & Perivascular", "PTER_per_nucleus_vs_all"],
    vlmc_nuclei=int(ss.loc["VLMC & Perivascular", "nuclei"]),
    endothelial_pter_vs_all=ss.loc["Endothelial", "PTER_per_nucleus_vs_all"],
    endothelial_nuclei=int(ss.loc["Endothelial", "nuclei"]),
    immune_nuclei=int(ss.loc["Immune", "nuclei"]), astrocyte_nuclei=int(ss.loc["Astrocyte", "nuclei"]),
    immune_c1ql3_per_nucleus=ss.loc["Immune", "C1QL3_per_nucleus"],
    l23it_c1ql3_per_nucleus=ss.loc["L2/3 IT", "C1QL3_per_nucleus"])

# ---------------------------------------------------------------- protein
pdb = pd.read_csv(RES / "proteomicsdb.tsv", sep="\t").set_index("tissue")
hs = pd.read_csv(RES / "hpa_summary.tsv", sep="\t").set_index("field").value
N["protein"] = dict(
    proteomicsdb_tissues=len(pdb), kidney_log10=pdb.loc["kidney", "log10_normalized_intensity"],
    cortex_log10=pdb.loc["cerebral cortex", "log10_normalized_intensity"],
    cortex_samples=int(pdb.loc["cerebral cortex", "samples"]), cortex_rank=int(pdb.loc["cerebral cortex", "rank"]),
    kidney_over_cortex=10 ** (pdb.loc["kidney", "log10_normalized_intensity"]
                              - pdb.loc["cerebral cortex", "log10_normalized_intensity"]),
    hpa_brain_ntpm=float(json.loads(hs["RNA tissue specific nTPM"])["brain"]))

json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
