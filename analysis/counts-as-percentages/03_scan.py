"""Scan every ClinicalTrials.gov results record for categorical outcome measures posted as percentages of participants
whose values in every arm are integers summing exactly to the arm's N (participant counts under a percentage unit).

Inputs : DATA/counts-as-percentages/raw_ctgov/page_*.json.gz (API v2, all studies with posted results)
         DATA/counts-as-percentages/raw_ctgov_conditions/page_*.json.gz (condition MeSH terms of the same studies)
Outputs: results/scan_summary.json, results/flagged.tsv, results/lenient_only.tsv, results/strata.tsv,
         results/samples.tsv, results/scanned_measures.tsv.gz
The rule and the controls are defined in common.py; the sampling for adjudication uses a fixed seed (below).
"""
import collections
import gzip
import json
import random

from common import (RAW, RAW_COND, RES, NCT_INDEX, BOR, DIV100, DECOYS, unit_class, blocks_of, evaluate, fmt_vals,
                    iter_pages)

# Top-level MeSH disease categories (from the conditions' MeSH terms and their ancestors), used as therapeutic areas.
TOP = {
    "Infections": "Infections", "Bacterial Infections and Mycoses": "Infections", "Virus Diseases": "Infections",
    "Parasitic Diseases": "Infections", "Neoplasms": "Neoplasms",
    "Musculoskeletal Diseases": "Musculoskeletal Diseases", "Digestive System Diseases": "Digestive System Diseases",
    "Stomatognathic Diseases": "Stomatognathic Diseases", "Respiratory Tract Diseases": "Respiratory Tract Diseases",
    "Otorhinolaryngologic Diseases": "Otorhinolaryngologic Diseases", "Nervous System Diseases": "Nervous System Diseases",
    "Eye Diseases": "Eye Diseases", "Urogenital Diseases": "Urogenital Diseases",
    "Male Urogenital Diseases": "Urogenital Diseases",
    "Female Urogenital Diseases and Pregnancy Complications": "Urogenital Diseases",
    "Female Urogenital Diseases": "Urogenital Diseases", "Pregnancy Complications": "Pregnancy Complications",
    "Cardiovascular Diseases": "Cardiovascular Diseases", "Hemic and Lymphatic Diseases": "Hemic and Lymphatic Diseases",
    "Congenital, Hereditary, and Neonatal Diseases and Abnormalities": "Congenital, Hereditary, and Neonatal",
    "Skin and Connective Tissue Diseases": "Skin and Connective Tissue Diseases",
    "Nutritional and Metabolic Diseases": "Nutritional and Metabolic Diseases",
    "Endocrine System Diseases": "Endocrine System Diseases", "Immune System Diseases": "Immune System Diseases",
    "Disorders of Environmental Origin": "Disorders of Environmental Origin", "Animal Diseases": "Animal Diseases",
    "Pathological Conditions, Signs and Symptoms": "Pathological Conditions, Signs and Symptoms",
    "Occupational Diseases": "Occupational Diseases", "Chemically-Induced Disorders": "Chemically-Induced Disorders",
    "Wounds and Injuries": "Wounds and Injuries", "Mental Disorders": "Mental Disorders",
}


def load_areas():
    m = {}
    for _, d in iter_pages(RAW_COND):
        for s in d["studies"]:
            n = s["protocolSection"]["identificationModule"]["nctId"]
            cb = s.get("derivedSection", {}).get("conditionBrowseModule", {})
            terms = {x.get("term") for x in cb.get("meshes", []) + cb.get("ancestors", [])}
            m[n] = sorted({TOP[t] for t in terms if t in TOP}) or ["none"]
    return m


def clean(x):
    return str(x).replace("\t", " ").replace("\n", " ").replace("\r", " ")


def main():
    RES.mkdir(parents=True, exist_ok=True)
    areas = load_areas()
    C = collections.Counter()
    decoy_flag = collections.Counter()
    strata = collections.defaultdict(collections.Counter)
    rows = []
    study_flag = collections.defaultdict(list)
    study_unflag = collections.defaultdict(list)
    seen = set()
    meta = {}
    npages = 0
    for _, d in iter_pages(RAW):
        npages += 1
        for s in d["studies"]:
            ps = s.get("protocolSection", {})
            nct = ps.get("identificationModule", {}).get("nctId")
            if nct in seen:
                C["duplicate_studies"] += 1
                continue
            seen.add(nct)
            C["studies_downloaded"] += 1
            oms = s.get("resultsSection", {}).get("outcomeMeasuresModule", {}).get("outcomeMeasures", [])
            spon = ps.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {}).get("class", "NA")
            if nct not in areas:
                C["studies_missing_area"] += 1
            branches = areas.get(nct, ["missing"])
            stype = ps.get("designModule", {}).get("studyType", "NA")
            st = ps.get("statusModule", {})
            first = st.get("resultsFirstPostDateStruct", {}).get("date") or "NA"
            last = st.get("lastUpdatePostDateStruct", {}).get("date") or "NA"
            refs = ps.get("referencesModule", {}).get("references", []) or []
            n_result_refs = sum(1 for r in refs if r.get("type") in ("RESULT", "DERIVED"))
            meta[nct] = dict(spon=spon, branches=";".join(branches), stype=stype, results_first_posted=first,
                             last_update_posted=last, n_result_refs=n_result_refs,
                             brief_title=ps.get("identificationModule", {}).get("briefTitle", ""))
            has_p = has_scanned = has_flag = False
            for i, o in enumerate(oms):
                C["outcome_measures_total"] += 1
                unit = o.get("unitOfMeasure") or ""
                p, pany, pwb = unit_class(unit)
                ptype = o.get("paramType", "")
                if ptype == "COUNT_OF_PARTICIPANTS":
                    for b in blocks_of(o):
                        e = evaluate(b)
                        if e["evaluable"]:
                            C["C2_cnt_blocks_evaluable"] += 1
                            C["C2_cnt_blocks_all_sumN"] += e["all_sumN"]
                if not pany:
                    continue
                C["Pany_measures"] += 1
                if p:
                    C["P_measures"] += 1
                    has_p = True
                blocks = list(blocks_of(o))
                evs = [(b, evaluate(b)) for b in blocks]
                if not any(e["evaluable"] for _, e in evs):
                    continue
                strict = any(e["strict"] for _, e in evs)
                lenient = any(e["lenient"] for _, e in evs)
                if p:
                    C["P_scanned_measures"] += 1
                    has_scanned = True
                    C["P_scanned_measures_wordboundary"] += pwb
                    C["P_strict_measures_wordboundary"] += pwb and strict
                    for b, e in evs:
                        if e["evaluable"]:
                            C["C3_P_blocks_evaluable"] += 1
                            C["C3_P_blocks_all_100"] += e["all_100"]
                            C["P_blocks_evaluable_all_sumN"] += e["all_sumN"]
                    for k in DECOYS:
                        if any(evaluate(b, k)["strict"] for b in blocks):
                            decoy_flag[k] += 1
                else:
                    C["Pany_nonP_scanned_measures"] += 1
                    C["Pany_nonP_strict_measures"] += strict
                title = o.get("title", "")
                bor = bool(BOR.search(title.lower()))
                ev_blocks = [(b, e) for b, e in evs if e["evaluable"]]
                ncat3 = any(len(b["labels"]) >= 3 for b, e in ev_blocks)
                div = any(a["N"] in DIV100 for b, e in ev_blocks for a in e["arms"])
                fb = [(b, e) for b, e in evs if e["strict"]] or [(b, e) for b, e in evs if e["lenient"]]
                if fb:
                    b, e = fb[0]
                    detail = " ; ".join(f"{a['g']}: {fmt_vals(a['vals'])} (sum {fmt_vals([a['sum']])}, "
                                        f"N {fmt_vals([a['N']])})" for a in e["arms"])
                    cats = " || ".join(b["labels"])
                    fdiv = any(a["N"] in DIV100 for a in e["arms"])
                    fncat3 = len(b["labels"]) >= 3
                    n_arms = len(e["arms"])
                else:
                    detail, cats, fdiv, fncat3, n_arms = "", "", div, ncat3, 0
                row = dict(nct=nct, idx=i, otype=o.get("type", ""), title=title, unit=unit, paramType=ptype,
                           unit_P=int(p), unit_P_wb=int(pwb), strict=int(strict), lenient=int(lenient),
                           n_blocks=len(blocks), bor_like=int(bor), ncat3=int(fncat3 if strict else ncat3),
                           n_div100=int(fdiv if strict else div), n_arms_flagblock=n_arms, spon=spon,
                           branches=";".join(branches), stype=stype, year=first[:4], categories=cats, values=detail)
                rows.append(row)
                if p:
                    has_flag |= strict
                    if strict:
                        study_flag[nct].append(i)
                        C["P_strict_measures"] += 1
                    if lenient:
                        C["P_lenient_measures"] += 1
                    if not lenient:
                        study_unflag[nct].append(i)
                    sv = [("sponsor_class", spon), ("study_type", stype), ("ncat>=3", row["ncat3"]),
                          ("bor_like", int(bor)), ("N_divides_100", row["n_div100"]),
                          ("results_first_post_year", first[:4])] + [("branch", br) for br in branches]
                    for key in sv:
                        strata[key]["scanned"] += 1
                        strata[key]["strict"] += strict
                        strata[key]["lenient"] += lenient
            if has_p:
                C["studies_with_P_measure"] += 1
            if has_scanned:
                C["P_scanned_studies"] += 1
                for key in [("sponsor_class", spon), ("study_type", stype)] + [("branch", br) for br in branches]:
                    strata[key]["studies_scanned"] += 1
                    strata[key]["studies_strict"] += has_flag
            if has_flag:
                C["P_strict_studies"] += 1

    rows.sort(key=lambda r: (r["nct"], r["idx"]))
    cols = ["nct", "idx", "otype", "title", "unit", "paramType", "unit_P", "unit_P_wb", "strict", "lenient", "n_blocks",
            "bor_like", "ncat3", "n_div100", "n_arms_flagblock", "spon", "branches", "stype", "year", "categories",
            "values"]
    with gzip.GzipFile(RES / "scanned_measures.tsv.gz", "wb", mtime=0) as gz:
        gz.write(("\t".join(cols) + "\n").encode())
        for r in rows:
            gz.write(("\t".join(clean(r[c]) for c in cols) + "\n").encode())
    mcols = ["results_first_posted", "last_update_posted", "n_result_refs", "brief_title"]
    with open(RES / "flagged.tsv", "w") as f:
        f.write("\t".join(cols + mcols) + "\n")
        for r in rows:
            if r["unit_P"] and r["strict"]:
                f.write("\t".join([clean(r[c]) for c in cols] + [clean(meta[r["nct"]][c]) for c in mcols]) + "\n")
    with open(RES / "lenient_only.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            if r["unit_P"] and r["lenient"] and not r["strict"]:
                f.write("\t".join(clean(r[c]) for c in cols) + "\n")
    with open(RES / "strata.tsv", "w") as f:
        f.write("stratum\tvalue\tscanned_measures\tstrict_measures\tlenient_measures\tscanned_studies\tstrict_studies\n")
        for (k, v), c in sorted(strata.items(), key=lambda x: (x[0][0], -x[1]["scanned"], str(x[0][1]))):
            f.write(f"{k}\t{v}\t{c['scanned']}\t{c['strict']}\t{c['lenient']}\t{c['studies_scanned']}\t"
                    f"{c['studies_strict']}\n")

    idx_rows = [r for r in rows if r["nct"] == NCT_INDEX and r["title"].startswith("Best Overall Response")]
    C1 = bool(idx_rows) and idx_rows[0]["strict"] == 1 and idx_rows[0]["unit_P"] == 1
    decoy_mean = sum(decoy_flag[k] for k in DECOYS) / len(DECOYS)

    # Sampling for adjudication (fixed seed): every flagged study other than PRESERVE 1 (up to 40),
    # one flagged measure each; 20 studies with an unflagged percentage measure, one such measure each.
    rng = random.Random(20261224)
    fl = sorted(n for n in study_flag if n != NCT_INDEX)
    fs = rng.sample(fl, min(40, len(fl)))
    flagged_sample = [(n, rng.choice(sorted(study_flag[n]))) for n in fs]
    un = sorted(study_unflag)
    us = rng.sample(un, min(20, len(un)))
    unflag_sample = [(n, rng.choice(sorted(study_unflag[n]))) for n in us]
    with open(RES / "samples.tsv", "w") as f:
        f.write("sample\tk\tnct\tidx\n")
        for k, (n, i) in enumerate(flagged_sample):
            f.write(f"flagged\t{k}\t{n}\t{i}\n")
        for k, (n, i) in enumerate(unflag_sample):
            f.write(f"unflagged\t{k}\t{n}\t{i}\n")

    summary = dict(pages=npages, counts=dict(sorted(C.items())),
                   decoy_strict_P_measures={str(k): decoy_flag[k] for k in DECOYS}, decoy_mean=decoy_mean,
                   C1_index_flagged=C1,
                   C2_share=C["C2_cnt_blocks_all_sumN"] / max(1, C["C2_cnt_blocks_evaluable"]),
                   C3_share=C["C3_P_blocks_all_100"] / max(1, C["C3_P_blocks_evaluable"]),
                   P_blocks_all_sumN_share=C["P_blocks_evaluable_all_sumN"] / max(1, C["C3_P_blocks_evaluable"]),
                   C4_ratio=(C["P_strict_measures"] / decoy_mean) if decoy_mean else None,
                   studies_with_meta=len(meta))
    with open(RES / "scan_summary.json", "w") as f:
        json.dump(summary, f, indent=1, sort_keys=True)
    print(json.dumps(summary, indent=1, sort_keys=True))
    print("flagged sample", flagged_sample)
    print("unflagged sample", unflag_sample)


if __name__ == "__main__":
    main()
