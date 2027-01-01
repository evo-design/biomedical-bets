"""Step 6: collect every number shown on the page into numbers.json (from results/ only; no network)."""
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CONFLICT, HERE, RES, read_tsv  # noqa: E402


def kv(name):
    out = {}
    for r in read_tsv(RES / name):
        v = r["value"]
        try:
            v = int(v)
        except ValueError:
            v = float(v)
        out[r["quantity"]] = v
    return out


lab = kv("label_summary.tsv")
pq = kv("pqtl_summary.tsv")
sweep = {r["SeqId"]: r for r in read_tsv(RES / "label_sweep.tsv")}
psweep = {r["SeqId"]: r for r in read_tsv(RES / "pqtl_sweep.tsv")}
olink = read_tsv(RES / "olink_line.tsv")
rows = read_tsv(RES / "rows_three.tsv")
tiers = read_tsv(RES / "tiers.tsv")
overlap = {r["SeqId"]: r for r in read_tsv(RES / "pair_overlap.tsv")}
papers = read_tsv(RES / "papers.tsv")
docs = read_tsv(RES / "documents.tsv")
versions = read_tsv(RES / "record_versions.tsv")
trials = read_tsv(RES / "trials.tsv")
searches = read_tsv(RES / "trial_searches.tsv")
pairs = read_tsv(RES / "paired_estimates.tsv")

reagents = {}
for sid, printed, measured in CONFLICT:
    s, p = sweep[sid], psweep[sid]
    lead_p = float(p["best_near_measured_log10p"])
    var, pos = p["best_near_measured"].split(" ")
    reagents[sid] = {
        "printed_gene": printed, "measured_gene": measured, "data38_rows": int(s["data38_rows"]),
        "vendor_entrez": int(s["vendor_entrez"]), "menus_v4_0_v4_1_v5_0": [int(s["menu_v4.0"]), int(s["menu_v4.1"]), int(s["menu_v5.0"])],
        "uniprot_data36": s["D36_uniprot"], "lead_variant": var, "lead_position_grch38": int(pos.split(":")[1]),
        "lead_chromosome": pos.split(":")[0], "lead_log10p": lead_p, "n_pqtl": int(p["n_pqtl"]),
        "pqtl_near_printed_gene": 0 if p["best_near_printed"] == "none" else 1,
        "printed_gene_tss_grch38": int(p["printed_TSS"]), "printed_gene_chr": p["printed_chr"],
        "measured_gene_tss_grch38": int(p["measured_TSS"]),
    }
ol = {}
for o in olink:
    ol[o["gene"]] = {"olink_cis_lead_log10p": float(o["olink_cis_log10p"]), "olink_assay": int(o["olink_rows"]) > 0,
                     "distance_to_reagent_lead_bp": None if o["distance_bp"] == "NA" else int(o["distance_bp"])}

wang_rows = {
    "total": len(rows), "quantitative_endpoints": sum(r["quantitative_endpoint"] == "True" for r in rows),
    "disease_endpoints": sum(r["quantitative_endpoint"] != "True" for r in rows),
    "mfap2_rows_vein_disease": sum(1 for r in rows if r["SeqId"] == "10569_28" and r["disease_code"] in ("I9_VARICVE", "I9_DISVEINLYMPH")),
}
tier = {r["SeqId"]: int(r["druggability_tier"].replace("Tier ", "")) for r in tiers}
ov = {sid: {"rows": int(o["rows"]), "pairs_shared": int(o["pairs_shared"]), "same_signs": int(o["pairs_shared_same_signs"]),
            "separate_reagent": o["separate_reagent"]} for sid, o in overlap.items()}

cls = {c: [p["paper"] for p in papers if p["class"] == c] for c in ("definite", "probable", "current name")}
gwas_legacy = [d for d in docs if d["paper"] == "GWAS Catalog" and d["name_printed"]]
gwas_current = [d for d in docs if d["paper"] == "GWAS Catalog" and not d["name_printed"]]
instr = {}
for d in docs:
    if d["instrument"] and d["instrument_grch38"] and d["instrument"] not in instr:
        instr[d["instrument"]] = {"grch38": d["instrument_grch38"], "reagent": d["reagent"],
                                  "dist_to_measured_tss_bp": int(d["dist_to_measured_tss"]),
                                  "dist_to_reagent_lead_bp": int(d["dist_to_reagent_lead"])}
ages_cis = {d["name_printed"]: {"signals": int(d["n_signals"]), "cis": int(d["n_cis"])}
            for d in docs if d["paper"] == "Gudjonsson 2022" and d.get("n_cis")}
tr = {t["nct"]: {"phases": t["phases"], "status": t["status"]} for t in trials}
# papers that print results for both DLK1 and SEMG2 (one protein under two names)
both = []
for key in sorted({d["paper"].replace(" correction", "") for d in docs if d["paper"] != "GWAS Catalog"}):
    txt = " ".join(d["text"] for d in docs if d["paper"].replace(" correction", "") == key)
    if re.search(r"\bDLK1\b", txt) and re.search(r"\bSEMG2\b", txt) and key in cls["definite"] + cls["probable"]:
        both.append(key)
if any(r["D36_gene"] == "DLK1" and r["class"] == "agree" for r in sweep.values()) and "6373_54" in sweep:
    both.append("Wang 2026")
pe = {}
for p in pairs:
    key = p["paper"].split()[0].lower() + ("_" + p["legacy_reagent"] if p["paper"] == "Wang 2026" else "")
    pe.setdefault(key, []).append({k: (float(v) if k.endswith("_estimate") else v) for k, v in p.items()})

numbers = {
    "nomination_tables": {
        "data38_rows": lab["data38_rows"], "data38_reagents": lab["data38_reagents"],
        "data39_reagents": lab["data39_reagents"], "data39_labels_identical": lab["data39_labels_identical"],
        "conflicts": lab["n_conflict"], "conflict_rows": lab["conflict_rows"], "agree": lab["n_agree"],
        "agree_via_hgnc_rename": lab["n_agree_via_HGNC_rename"], "agree_but_not_vendor": lab["n_agree_not_vendor"],
        "data36_reagents": lab["data36_reagents"], "data36_annotation_added": lab["data36_annotation_added"],
        "annotation_added_among_410": lab["annotation_added_in_410"], "eldjarn_st2_reagents": lab["st2_reagents"],
        "vendor_reagents": lab["vendor_probes"], "reagents_mapping_to_printed_genes": lab["reagents_mapping_to_printed_genes"],
        "genes_measured": lab["genes_measured"], "genes_by_printed_label": lab["genes_by_printed_label"],
        "data37_pqtl_reagents": lab["data37_reagents"], "data37_three_present": lab["data37_three_present"],
        "annotation_added_outside_410": sorted(r["gene"] for r in read_tsv(RES / "annotation_added.tsv") if r["in_nomination_tables"] == "False"),
        "wang_maintext_mentions_six_genes": sum(int(r["mentions"]) for r in read_tsv(RES / "wang_maintext_mentions.tsv")),
    },
    "reagents": reagents,
    "pqtl": {
        "st19_rows": pq["st19_rows"], "st19_reagents": pq["st19_reagents"], "st19_floor_log10p": pq["st19_floor_log10p"],
        "calibration_agree_n": pq["agree_n"], "calibration_near_printed": pq["agree_near_printed"],
        "calibration_pct": pq["agree_near_printed_pct"], "calibration_no_coordinate": pq["agree_no_coordinate"],
        "conflict_near_printed": pq["conflict_near_printed"], "conflict_near_measured": pq["conflict_near_measured"],
        "window_mb": 1,
    },
    "olink": ol,
    "wang_rows": wang_rows,
    "druggability_tier": tier,
    "pair_overlap": ov,
    "propagation": {
        "papers_definite": len(cls["definite"]), "papers_probable": len(cls["probable"]),
        "papers_legacy_total": len(cls["definite"]) + len(cls["probable"]),
        "records_legacy_incl_2026": len(cls["definite"]) + len(cls["probable"]) + 1,
        "papers_current_name": len(cls["current name"]),
        "definite": cls["definite"], "probable": cls["probable"],
        "first_year": min(int(p["year"]) for p in papers if p["class"] in ("definite", "probable")),
        "gwas_catalog_legacy_records": len(gwas_legacy), "gwas_catalog_current_records": len(gwas_current),
        "gwas_catalog_legacy_sample_sizes": sorted(int(d["text"].split(" | ")[2].split()[0].replace(",", "")) for d in gwas_legacy),
        "ages_cis_signals": ages_cis,
        "instruments": instr,
        "records_version_checked": len(versions),
        "records_with_later_version": sum(1 for v in versions if v["pmc_versions"] != "1"),
        "records_corrected": sum(1 for v in versions if v["corrections"] != "none"),
    },
    "paired_estimates": pe,
    "papers_with_dlk1_and_semg2": sorted(both), "n_papers_with_dlk1_and_semg2": len(both),
    "trials": tr,
    "trial_searches_hits": {s["query"]: int(s["studies"]) for s in searches},
    "dlk1_phase1_agents": sum(1 for t in ("NCT06636435", "NCT06041516") if tr[t]["phases"] == "PHASE1"),
    "rhcc10_completed_trials": sum(1 for t in ("NCT01473264", "NCT01941745") if tr[t]["status"] == "COMPLETED"),
    # phase labels for Fig. 2C, e.g. "PHASE1|PHASE2" -> "1/2"
    "dlk1_trial_phases": ", ".join(sorted({tr[t]["phases"].replace("PHASE", "").replace("|", "/")
                                          for t in ("NCT06636435", "NCT06041516")})),
    "rhcc10_trial_phases": ", ".join(sorted({tr[t]["phases"].replace("PHASE", "").replace("|", "/")
                                            for t in ("NCT01473264", "NCT01941745")})),
}
with open(HERE / "numbers.json", "w") as f:
    json.dump(numbers, f, indent=1, sort_keys=True)
    f.write("\n")
print(json.dumps(numbers, indent=1, sort_keys=True)[:4000])
