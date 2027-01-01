"""Write numbers.json (every number shown on the page) from results/*.tsv only (query sequences included).

    python3 analysis/wild-mammal-knockouts/apoc3_camelids/05_numbers.py
"""
import json
from collections import Counter
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
SIGNAL = 20          # human apoC-III signal peptide, precursor residues 1-20 (UniProt P02656)
SITE = 83            # human precursor glutamate replaced by the camelid stop


def rd(name):
    return pd.read_csv(RES / name, sep="\t", keep_default_na=False)


N = {}
Q = rd("query_proteins.tsv").set_index("query").sequence
human, pig = Q["hs_APOC3"].upper(), Q["ss_APOC3"].upper()

# ---------------------------------------------------------------- TOGA
C = rd("toga_calls.tsv")
cam = C[C.order == "Tylopoda"]
L = rd("toga_lesions.tsv")
Lu = L[L["mask"] == "unmasked"]
camL = Lu[Lu.order == "Tylopoda"]
per_cam = camL.groupby("dir").size().reindex(cam.dir, fill_value=0)
S = rd("toga_shared.tsv")
assert len(S) == 1, S
shared = S.iloc[0]
rum = C[C.order == "Ruminantia"]
fs82 = Lu[(Lu.order == "Ruminantia") & (Lu.codon == 82) & Lu.type.str.startswith("FS")]
stop83_other = Lu[(Lu.order != "Tylopoda") & (Lu.codon == SITE) & (Lu.type == "STOP")]
cls = Counter(C.APOC3)
N["toga"] = {
    "assemblies": int(len(C)),
    "classes": {k: int(v) for k, v in sorted(cls.items())},
    "ul_assemblies": int(cls["UL"]), "l_assemblies": int(cls["L"]), "intact_assemblies": int(cls["I"]),
    "camelid_assemblies": int(len(cam)), "camelid_ul": int((cam.APOC3 == "UL").sum()),
    "camelid_species": int(cam.species.str.split().str[:2].str.join(" ").nunique()),
    "camelid_genera": int(cam.species.str.split().str[0].nunique()),
    "camelid_unmasked_lesions_each": sorted(set(int(x) for x in per_cam)),
    "camelid_frameshifts": int(camL.type.str.startswith("FS").sum()),
    "shared_exon": int(shared.exon), "shared_codon": int(shared.codon), "shared_type": shared.type,
    "shared_change": shared.change, "shared_n": int(shared.n_assemblies),
    "camelid_intact_codons_prop": sorted(set(round(float(x), 2) for x in
                                             L[(L.order == "Tylopoda") & (L.intact_codons_prop != "")].intact_codons_prop)),
    "ruminant_assemblies": int(len(rum)), "ruminant_fs82_assemblies": int(fs82.dir.nunique()),
    "ruminant_fs82_changes": sorted(set(fs82.change)),
    "other_ungulate_stop83_assemblies": int(stop83_other.dir.nunique()),
    "mutation_tables_read": int(C.order.isin(["Tylopoda", "Suina", "Ruminantia", "Whippomorpha"]).sum()),
    "l_by_family": {k: int(v) for k, v in sorted(Counter(C[C.APOC3 == "L"].family).items())},
    "l_bats": int(((C.APOC3 == "L") & (C.order == "Chiroptera")).sum()),
    "l_species": sorted(set(C[C.APOC3 == "L"].species)),
    "ul_noncamelid": int(((C.APOC3 == "UL") & (C.order != "Tylopoda")).sum()),
    "ul_by_order": {k: int(v) for k, v in sorted(Counter(C[C.APOC3 == "UL"].order).items())},
    "camelid_apoa1_calls": {k: int(v) for k, v in sorted(Counter(cam.APOA1).items())},
}

# ---------------------------------------------------------------- raw genome regions
G = rd("genome_checks.tsv")
gc = G[G.group == "camelid"]
pg = G[G.group == "control"].iloc[0]
N["genomes"] = {
    "camelid_assemblies": int(len(gc)), "camelid_species": int(gc.species.nunique()),
    "independent_individuals": int((gc.individual == "other").sum()),
    "stop_TAA": int((gc.site_codon == "TAA").sum()),
    "pig_codon": pg.site_codon, "pig_aa": pg.site_aa,
    "pig_query_one_stop_no_fs": int(((gc.ss_APOC3_st == 1) & (gc.ss_APOC3_fs == 0)).sum()),
    "cattle_query_one_stop_no_fs": int(((gc.bt_APOC3_st == 1) & (gc.bt_APOC3_fs == 0)).sum()),
    "human_query_unaligned": int((gc.hs_APOC3_qcov.astype(str).isin(["", "0", "0.0"])).sum()),
    "apoa1_intact": int(((gc.hs_APOA1_qcov.astype(float) == 1) & (gc.hs_APOA1_fs == 0) & (gc.hs_APOA1_st == 0)).sum()),
    "pig_apoc3_intact": bool(pg.ss_APOC3_st == 0 and pg.ss_APOC3_fs == 0 and float(pg.ss_APOC3_qcov) == 1),
    "segment_len": int(G.segment_len.astype(int).unique().item()),
    "segment_score_camelid_max": float(gc.segment_best_score.max()),
    "segment_score_camelid_min": float(gc.segment_best_score.min()),
    "segment_null_p95_max": float(gc.segment_null_p95.max()),
    "segment_null_p95_min": float(gc.segment_null_p95.min()),
    "region_kb_min": round(G.region_len.astype(int).min() / 1000, 1),
    "region_kb_max": round(G.region_len.astype(int).max() / 1000, 1),
    "region_kb_round": round(G.region_len.astype(int).sum() / len(G) / 1000),
    "segment_null_max_max": float(gc.segment_null_max.max()),
    "segment_null_rank_p_min_camelid": float(gc.segment_null_rank_p.min()),
    "segment_score_pig": float(pg.segment_best_score), "segment_null_max_pig": float(pg.segment_null_max),
    "shuffles": int(G.n_shuffles.astype(int).unique().item()),
    "exon4_peptides": sorted(set(gc.exon4_peptide)),
}

# ---------------------------------------------------------------- RefSeq models and the predicted protein
R = rd("refseq_models.tsv")
m = R.iloc[0]
assert (R.length == 80).all() and (R.x_position == 63).all() and (R.human_residue_at_x == SITE).all()
gap_start, gap_end = int(m.gap_start_min), int(m.gap_start_min) + int(m.human_gap_len) - 1
assert (R.gap_start_min == R.gap_start_max).all()
pre = m.sequence[:int(m.x_position) - 1]
# camelid model residue aligned to each human precursor residue (ungapped alignment with the 20-residue gap)
aligned = {}
for h in range(1, len(human) + 1):
    if h < gap_start:
        aligned[h] = pre[h - 1] if h - 1 < len(pre) else None
    elif h > gap_end:
        j = h - 1 - int(m.human_gap_len)
        aligned[h] = pre[j] if j < len(pre) else None
aro = [h for h in range(60, len(human) + 1) if human[h - 1] in "FWY"]
kept = [h - SIGNAL for h in aro if aligned.get(h) and aligned[h] in "FWY"]
lost = [h - SIGNAL for h in aro if not aligned.get(h)]
changed = [h - SIGNAL for h in aro if aligned.get(h) and aligned[h] not in "FWY"]
# lysines 58 and 60 of the mature protein, whose joint replacement almost eliminated lipid binding (cited on the page)
LYS = [58, 60]
assert all(human[k + SIGNAL - 1] == "K" for k in LYS)
lys_kept = [k for k in LYS if aligned.get(k + SIGNAL) == "K"]
N["protein"] = {
    "human_precursor": len(human), "human_mature": len(human) - SIGNAL, "signal_peptide": SIGNAL,
    "pig_precursor": len(pig), "site_precursor": SITE, "site_mature": SITE - SIGNAL, "human_site_aa": human[SITE - 1],
    "residues_removed_by_stop": len(human) - SITE + 1,
    "camelid_after_stop_peptides": sorted(set(gc.after_stop_peptide)),
    "camelid_after_stop_len": sorted(set(len(x.rstrip("*")) for x in gc.after_stop_peptide)),
    "camelid_residues_before_stop": int(m.residues_before_x),
    "camelid_mature_predicted": int(m.residues_before_x) - SIGNAL,
    "camelid_mature_fraction_of_human": round((int(m.residues_before_x) - SIGNAL) / (len(human) - SIGNAL), 2),
    "gap_len": int(m.human_gap_len), "gap_precursor_start": gap_start, "gap_precursor_end": gap_end,
    "gap_mature_start": gap_start - SIGNAL, "gap_mature_end": gap_end - SIGNAL,
    "aromatic_mature_kept": kept, "aromatic_mature_lost": lost, "aromatic_mature_changed": changed,
    "lysines_mature_kept": lys_kept,
    "refseq_models": int(len(R)), "refseq_length": int(m.length), "refseq_low_quality": int(R.low_quality.sum()),
    "refseq_corrected_stops": sorted(set(int(x) for x in R.corrected_genomic_stops)),
    "refseq_x_position": int(m.x_position),
    "refseq_species": int(R.species.nunique()),
}

# ---------------------------------------------------------------- liver RNA
K = rd("rnaseq_kmers.tsv")
spots = int(pd.read_csv(HERE / "rnaseq_runs.tsv", sep="\t").spots_read.astype(int).unique().item())   # one value for all runs
scanned = K[K.kmer == "reads_scanned"].reads.astype(int)
assert (scanned == 2 * spots).all(), scanned                     # both mates of every spot were read
runs = {}
for run, g in K.groupby("run"):
    d = dict(zip(g.kmer, g.reads.astype(int)))
    d["spliced_to_unspliced"] = round(d["spliced_ex3_ex4"] / max(1, d["unspliced_ex3"]), 0)
    runs[run] = d
N["rna"] = {"runs": runs, "n_runs": len(runs), "spots_per_run": int(spots), "spots_per_run_millions": (spots // 10**6 if spots % 10**6 == 0 else round(spots / 1e6, 1)),
            "stop_reads_total": int(sum(d["stop_TAA"] for d in runs.values())),
            "ancestral_reads_total": int(sum(d["anc_GAG"] + d["anc_GAA"] for d in runs.values())),
            "stop_reads_min": int(min(d["stop_TAA"] for d in runs.values())),
            "stop_reads_max": int(max(d["stop_TAA"] for d in runs.values()))}

out = HERE / "numbers.json"
out.write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps(N, indent=1, sort_keys=True))
