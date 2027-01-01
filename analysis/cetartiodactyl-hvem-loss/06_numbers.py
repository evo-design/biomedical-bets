"""Collect every number shown on the bet page into numbers.json (reads only results/*.tsv)."""
import csv
import json
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
CET = ["Ruminantia", "Suina", "Tylopoda", "Whippomorpha"]
GROUPS = CET + ["other"]
GENES = ["TNFRSF14", "BTLA", "CD160", "TNFSF14", "LTBR"]


def read(name):
    return list(csv.DictReader(open(RES / name), delimiter="\t"))


def classes(rows, gene):
    c = Counter(r[gene] for r in rows)
    out = {k: c.get(k, 0) for k in ("I", "PI", "UL", "L", "M", "PM", "PG", "NA")}
    out["intact"] = out["I"] + out["PI"]
    out["missing_or_other"] = out["M"] + out["PM"] + out["PG"] + out["NA"]
    out["n"] = len(rows)
    return out


calls = read("toga_calls.tsv")
cet = [r for r in calls if r["group"] in CET]
N = {"toga": {"n_assemblies": len(calls), "n_cetartiodactyl": len(cet), "n_other": len(calls) - len(cet)}}
T = N["toga"]
for g in GENES:
    T[g] = {"cetartiodactyl": classes(cet, g), "other": classes([r for r in calls if r["group"] == "other"], g),
            **{grp: classes([r for r in calls if r["group"] == grp], g) for grp in CET}}
tc = T["TNFRSF14"]["cetartiodactyl"]
T["TNFRSF14"]["determinate_cetartiodactyl"] = tc["n"] - tc["UL"] - tc["missing_or_other"]
T["TNFRSF14"]["lost_share_determinate"] = round(tc["L"] / T["TNFRSF14"]["determinate_cetartiodactyl"], 4)
T["TNFRSF14"]["other_intact_I"] = T["TNFRSF14"]["other"]["I"]

proj = read("toga_projected.tsv")
T["shared_fs"] = {g: {"with": sum(int(p["shared_fs"]) for p in proj if p["group"] == g),
                      "with_unmasked": sum(int(p["shared_fs_unmasked"]) for p in proj if p["group"] == g),
                      "projected": sum(1 for p in proj if p["group"] == g)} for g in GROUPS}
for g in GROUPS:
    s = T["shared_fs"][g]
    s["pct"] = round(100 * s["with"] / s["projected"], 1)
T["shared_fs"]["cetruminantia_with"] = T["shared_fs"]["Ruminantia"]["with"] + T["shared_fs"]["Whippomorpha"]["with"]
T["shared_fs"]["cetruminantia_projected"] = (T["shared_fs"]["Ruminantia"]["projected"]
                                             + T["shared_fs"]["Whippomorpha"]["projected"])

# TOGA lesions of a few reference assemblies (unmasked frameshifts and stops of the TNFRSF14 projection)
les = read("toga_lesions.tsv")
# assemblies without the codon-89 deletion that carry a one-base deletion at the next codon (human codons 89 and 90,
# GGC CTA, meet in a CC pair, so a deleted C can be placed in either codon)
with89 = {p["assembly"] for p in proj if p["shared_fs"] == "1"}
at90 = {r["assembly"] for r in les if (r["exon"], r["codon"], r["type"], r["change"]) == ("3", "90", "FS_DEL", "-1")}
grp_of = {p["assembly"]: p["group"] for p in proj}
T["shared_fs"]["codon90_only"] = {g: sum(1 for a in at90 - with89 if grp_of.get(a) == g) for g in GROUPS}
T["shared_fs"]["codon90_only"]["cetruminantia"] = (T["shared_fs"]["codon90_only"]["Ruminantia"]
                                                   + T["shared_fs"]["codon90_only"]["Whippomorpha"])
ex = {}
for asm in ("susScr11", "bosTau9", "HLturTru5", "HLcamDro3A", "HLcamDro2"):
    rows = [r for r in les if r["assembly"] == asm and r["mask"] == "unmasked" and r["type"] in ("FS_DEL", "FS_INS", "STOP")]
    ex[asm] = {"frameshift_codons": sorted({int(r["codon"]) for r in rows if r["type"].startswith("FS")}),
               "stop_codons": sorted({int(r["codon"]) for r in rows if r["type"] == "STOP"}),
               "n_frameshifts": len({(r["exon"], r["codon"]) for r in rows if r["type"].startswith("FS")}),
               "deleted_exons": sorted({int(r["exon"]) for r in les if r["assembly"] == asm and r["type"] == "Deleted exon"})}
T["examples"] = ex

# direct reading of the locus
loc = read("locus.tsv")
exons = read("locus_exons.tsv")
events = read("locus_events.tsv")
L = {}
for r in loc:
    lab = r["label"]
    mine = [x for x in exons if x["label"] == lab]
    ev = [e for e in events if e["label"] == lab]
    L[lab] = {"accession": r["accession"], "assembly_name": r["assembly_name"], "seqid": r["seqid"],
              "window_start": int(r["window_start"]), "window_end": int(r["window_end"]),
              "window_kb": round(int(r["window_len"]) / 1000, 1), "window_N": int(r["window_N"]),
              "window_gc_pct": round(100 * float(r["window_gc"]), 1),
              "TNFRSF14_annotated": int(r["TNFRSF14_annotated"]),
              "mp_qcov_pct": round(100 * float(r["mp_qcov"]), 1),
              "mp_identity_pct": round(100 * float(r["mp_identity"]), 1) if r["mp_identity"] else None,
              "mp_fs": int(r["mp_fs"]) if r["mp_fs"] else None, "mp_st": int(r["mp_st"]) if r["mp_st"] else None,
              "mp_relaxed_qcov_pct": round(100 * float(r["mp_relaxed_qcov"]), 1),
              "exons_found": int(r["exons_found"]), "exons_found_list": [int(x["exon"]) for x in mine if x["found"] == "1"],
              "exon_cover_pct": {x["exon"]: round(100 * float(x["covered"])) for x in mine if x["found"] == "1"},
              "exon_identity_pct": {x["exon"]: round(float(x["identity"])) for x in mine if x["found"] == "1"},
              "frameshifts": int(r["frameshifts"]), "stops": int(r["stops"]),
              "frameshift_codons": [int(e["human_codon"]) for e in ev if e["type"] == "frameshift"],
              "frameshift_changes": [e["change"] for e in ev if e["type"] == "frameshift"],
              "compensated": sum(1 for e in ev if e["type"] == "compensated"),
              "stop_codons": [int(e["human_codon"]) for e in ev if e["type"] == "stop"]}
N["locus"] = L
N["locus"]["cet_labels"] = [r["label"] for r in loc if r["group"] != "control"]
N["locus"]["cet_window_N_total"] = sum(L[k]["window_N"] for k in N["locus"]["cet_labels"])
N["locus"]["cet_max_exons_found"] = max(L[k]["exons_found"] for k in N["locus"]["cet_labels"])
N["locus"]["cet_min_exons_found"] = min(L[k]["exons_found"] for k in N["locus"]["cet_labels"])
N["locus"]["n_exons"] = len([x for x in exons if x["label"] == "human"])
# human HVEM length from the coding exons (02_locus.py checks the CDS against UniProt Q92956), less the stop codon
N["locus"]["human_protein_aa"] = sum(int(x["exon_nt"]) for x in exons if x["label"] == "human") // 3 - 1
N["locus"]["window_kb_range"] = [min(L[k]["window_kb"] for k in N["locus"]["cet_labels"]),
                                 max(L[k]["window_kb"] for k in N["locus"]["cet_labels"])]

# whole-genome search
gh = read("genome_hits.tsv")
G = {}
for lab in sorted({r["label"] for r in gh}):
    mine = [r for r in gh if r["label"] == lab and r["rank"] != "0"]  # rank 0: no alignment anywhere in the genome
    G[lab] = {"n_hits": len(mine), "n_intact": sum(int(r["intact"]) for r in mine)}
    if mine:
        best = mine[0]
        G[lab].update({"best_qcov_pct": round(100 * float(best["qcov"]), 1),
                       "best_identity_pct": round(100 * float(best["identity"]), 1),
                       "best_in_window": int(best["in_window"]), "best_fs": int(best["fs"]), "best_st": int(best["st"]),
                       "max_qcov_pct": round(100 * max(float(r["qcov"]) for r in mine), 1)})
N["genome"] = G
N["genome"]["cet_intact_total"] = sum(G[k]["n_intact"] for k in G if k != "horse")

# RNA
rc = {r["feature"]: r for r in read("rna_counts.tsv")}
N["rna"] = {k: {"reads": int(v["reads"]), "rpm": round(float(v["reads_per_million"]), 2) if v["reads_per_million"] else None}
            for k, v in rc.items()}
N["rna"]["reads_streamed_millions"] = round(int(rc["reads_streamed"]["reads"]) / 1e6, 1)
N["rna"]["sites"] = [{k: (int(v) if k in ("covering", "with_indel", "human_codon", "genome_pos") else v) for k, v in s.items()}
                     for s in read("rna_sites.tsv")]

# ortholog annotation
INTS = ("orthologs", "species", "mammal_species", "cetartiodactyl_species", "cetartiodactyl_genomes_in_resource")
N["annotation"] = {}
for r in read("annotation.tsv"):
    key = {"NCBI Gene orthologs": f"ncbi_{r['gene']}", "Ensembl Compara orthologues": f"ensembl_{r['gene']}",
           "NCBI Gene record": f"ncbi_record_{r['gene']}_{r['id'].replace(' ', '_')}"}[r["resource"]]
    N["annotation"][key] = {k: (int(v) if k in INTS and v != "" else v) for k, v in r.items()}
rec = [v for k, v in N["annotation"].items() if k.startswith("ncbi_record_TNFRSF14_") and v["id"] != "human"]
N["annotation"]["tnfrsf14_record_species_checked"] = len(rec)
N["annotation"]["tnfrsf14_record_species_with_record"] = sum(1 for v in rec if v["orthologs"] > 0)

json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps({k: N[k] for k in ("locus",)}, indent=0)[:1500])
