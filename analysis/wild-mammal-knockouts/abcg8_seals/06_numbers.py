"""Collect every number shown on the page into numbers.json (from results/ only)."""
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def rows(name):
    return list(csv.DictReader(open(RES / name), delimiter="\t"))


n = {}

# genome windows
win = rows("windows.tsv")
seal = [r for r in win if r["group"] == "true seal"]
out = [r for r in win if r["group"] == "outgroup"]
assert {r["query"] for r in win} == {"dog", "walrus"}
n["seal_assemblies"] = len({r["label"] for r in seal})
n["seal_taxa"] = len({r["species"] for r in seal})
n["seal_tribes"] = len({r["tribe_or_family"] for r in seal})
n["seal_assemblies_77bp"] = len({r["label"] for r in seal if r["window_len"] == "77" and r["allele"] == "deletion"})
n["seal_assemblies_77bp_both_queries"] = len({r["label"] for r in seal}) - len(
    {r["label"] for r in seal if r["window_len"] != "77" or r["allele"] != "deletion"})
n["outgroup_assemblies"] = len({r["label"] for r in out})
n["outgroup_assemblies_81bp"] = len({r["label"] for r in out}) - len(
    {r["label"] for r in out if r["window_len"] != "81" or r["allele"] != "intact"})
n["total_assemblies"] = len({r["label"] for r in win})
n["pinniped_outgroup_assemblies"] = len({r["label"] for r in out if r["tribe_or_family"] in ("Odobenidae", "Otariidae")})
seal_lens = {int(r["window_len"]) for r in seal}
out_lens = {int(r["window_len"]) for r in out}
assert len(seal_lens) == 1 and len(out_lens) == 1, (seal_lens, out_lens)
n["window_len_seal"] = seal_lens.pop()
n["window_len_intact"] = out_lens.pop()
n["net_deletion_bp"] = n["window_len_intact"] - n["window_len_seal"]
# where the gap falls: placements of a net_deletion_bp gap in the walrus window that leave the fewest mismatches with
# each true-seal window, with codons numbered from human codon 149 at window position 0 (codons 149 to 175, 81 bases)
FIRST_CODON, LAST_CODON = 149, 175
assert 3 * (LAST_CODON - FIRST_CODON + 1) == n["window_len_intact"]
wal = {r["window_seq"] for r in out if r["label"] == "odoros"}
assert len(wal) == 1
wal = wal.pop()
k = n["net_deletion_bp"]
best = set()
for sq in {r["window_seq"] for r in seal}:
    score = {i: sum(a != b for a, b in zip(wal[:i] + wal[i + k:], sq)) for i in range(len(wal) - k + 1)}
    m = min(score.values())
    best |= {i for i, v in score.items() if v == m}
gap_codons = {FIRST_CODON + p // 3 for i in best for p in range(i, i + k)}
n["gap_placements"] = len(best)
n["gap_codon_first"], n["gap_codon_last"] = min(gap_codons), max(gap_codons)
assert n["seal_assemblies_77bp_both_queries"] == n["seal_assemblies"]
assert n["outgroup_assemblies_81bp"] == n["outgroup_assemblies"]

# TOGA
toga = rows("toga_calls.tsv")
ts = [r for r in toga if r["group"] == "true seal" and r["preferred"] == "1"]
nonseal = [r for r in toga if r["group"] != "true seal"]
n["toga_carnivore_assemblies"] = len(toga)
n["toga_seal_species"] = len(ts)
n["toga_seal_codon163"] = sum(r["codon163_event"] != "-" for r in ts)
n["toga_seal_both_lost_or_uncertain"] = sum(r["ABCG5"] in ("L", "UL") and r["ABCG8"] in ("L", "UL") for r in ts)
n["toga_seal_abcg8_strict_lost"] = sum(r["ABCG8"] == "L" for r in ts)
n["toga_seal_abcg5_strict_lost"] = sum(r["ABCG5"] == "L" for r in ts)
n["toga_nonseal_assemblies"] = len(nonseal)
n["toga_nonseal_codon163"] = sum(r["codon163_event"] != "-" for r in nonseal)
n["toga_otarioid_assemblies"] = sum(r["group"] == "eared seal or walrus" for r in toga)
n["toga_other_carnivore_assemblies"] = sum(r["group"] == "other carnivore" for r in toga)
n["toga_otarioid_species"] = sum(r["group"] == "eared seal or walrus" and r["preferred"] == "1" for r in toga)
n["toga_other_carnivore_species"] = sum(r["group"] == "other carnivore" and r["preferred"] == "1" for r in toga)
n["toga_other_carnivore_abcg8_lost"] = sum(r["ABCG8"] == "L" for r in toga if r["group"] == "other carnivore")
n["toga_other_carnivore_abcg8_uncertain"] = sum(r["ABCG8"] == "UL" for r in toga if r["group"] == "other carnivore")
n["toga_otarioid_abcg8_lost"] = sum(r["ABCG8"] == "L" for r in toga if r["group"] == "eared seal or walrus")

# RefSeq models
ref = {r["accession"]: r for r in rows("refseq_models.tsv")}
gen = {r["species"]: r for r in rows("refseq_genomic_cds.tsv")}
n["refseq_harbor_inserted"] = int(ref["XM_032411210.2"]["inserted_bases"])
n["refseq_gray_inserted"] = int(ref["XM_036073712.2"]["inserted_bases"])
n["refseq_seal_models"] = sum(r["group"] == "true seal" for r in ref.values())
n["refseq_seal_models_low_quality"] = sum(r["group"] == "true seal" and r["low_quality"] == "1" for r in ref.values())
n["refseq_harbor_internal_stops"] = int(gen["Phoca vitulina"]["internal_stops"])
n["refseq_gray_internal_stops"] = int(gen["Halichoerus grypus"]["internal_stops"])
n["refseq_sealion_inserted"] = int(ref["XM_035728905.1"]["inserted_bases"])
n["refseq_sealion_deleted"] = int(ref["XM_035728905.1"]["deleted_bases"])

# liver RNA
liv = {r["common_name"]: r for r in rows("liver_counts.tsv")}
key = {"Northern fur seal": "furseal", "California sea lion": "sealion", "Spotted seal": "spotted",
       "Ringed seal": "ringed", "Weddell seal": "weddell"}
for name, k in key.items():
    r = liv[name]
    n[f"liver_{k}_reads_million"] = round(int(r["reads"]) / 1e6, 1)
    for g in ("ABCG8", "ABCG5", "ABCB11", "CYP7A1"):
        n[f"liver_{k}_{g}"] = int(r[g])
    n[f"liver_{k}_ABCG8_per10M"] = round(int(r["ABCG8"]) / int(r["reads"]) * 1e7, 1)
    n[f"liver_{k}_ABCB11_per10M"] = round(int(r["ABCB11"]) / int(r["reads"]) * 1e7, 1)
seal_runs = [liv[x] for x in ("Spotted seal", "Ringed seal", "Weddell seal")]
ot_runs = [liv[x] for x in ("Northern fur seal", "California sea lion")]
n["liver_seal_ABCG8_total"] = sum(int(r["ABCG8"]) for r in seal_runs)
n["liver_seal_reads_million"] = round(sum(int(r["reads"]) for r in seal_runs) / 1e6, 1)
n["liver_seal_ABCB11_min"] = min(int(r["ABCB11"]) for r in seal_runs)
n["liver_otariid_ABCG8_min"] = min(int(r["ABCG8"]) for r in ot_runs)
n["liver_furseal_ratio_g8_b11"] = round(int(liv["Northern fur seal"]["ABCG8"]) / int(liv["Northern fur seal"]["ABCB11"]), 3)
n["liver_sealion_ratio_g8_b11"] = round(int(liv["California sea lion"]["ABCG8"]) / int(liv["California sea lion"]["ABCB11"]), 2)
n["liver_spotted_ratio_g8_b11"] = round(int(liv["Spotted seal"]["ABCG8"]) / int(liv["Spotted seal"]["ABCB11"]), 3)
n["liver_runs"] = len(liv)
n["liver_abcg8_reads_spanning_codon163"] = sum(int(r["reads_spanning_site"]) for r in rows("liver_site.tsv"))

# Logan raw-read contigs
lr = rows("logan_runs.tsv")
lc = rows("logan_contigs.tsv")
sr = [r for r in lr if r["group"] == "true seal"]
n["logan_seal_runs"] = len(sr)
n["logan_seal_runs_spanning"] = sum(int(r["spanning"]) > 0 for r in sr)
n["logan_seal_runs_deletion_only"] = sum(int(r["spanning"]) > 0 and int(r["deletion"]) == int(r["spanning"]) for r in sr)
n["logan_seal_contigs_intact"] = sum(int(r["intact"]) for r in sr)
n["logan_otariid_runs"] = sum(r["group"] == "outgroup" for r in lr)
n["logan_otariid_runs_intact"] = sum(r["group"] == "outgroup" and int(r["intact"]) > 0 and int(r["deletion"]) == 0
                                     for r in lr)
ab = [float(r["abundance"]) for r in lc if r["group"] == "true seal" and r["allele"] != "off-target"]
n["logan_seal_min_abundance"] = round(min(ab), 1)
n["logan_seal_max_abundance"] = round(max(ab), 1)

(HERE / "numbers.json").write_text(json.dumps(n, indent=1, sort_keys=True) + "\n")
print(json.dumps(n, indent=1, sort_keys=True))
