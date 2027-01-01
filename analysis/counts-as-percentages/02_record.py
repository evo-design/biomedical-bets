"""PRESERVE 1 (NCT04607668): read the best-overall-response (BOR) outcome of today's registry record, compare it with
the trial report's Supplementary Table 2 and the record's own objective response rate (ORR), quote the statistical
analysis plan, and check the unit of response outcomes in the other trilaciclib records.

Inputs : DATA/counts-as-percentages/docs/ (fetch_data.sh)
Outputs: results/preserve1_bor.tsv, results/preserve1.json, results/trilaciclib_siblings.tsv
"""
import datetime as dt
import hashlib
import io
import json
import re
import shutil
import subprocess
import xml.etree.ElementTree as ET
import zipfile

from common import DOCS, RES, NCT_INDEX

CATS = ["Complete response", "Partial response", "Stable disease", "Progressive disease", "Not evaluable"]
ARMS = {"OG000": "trilaciclib", "OG001": "placebo"}
W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"


def sha(b):
    return hashlib.sha256(b).hexdigest()


def outcome(oms, title):
    hits = [o for o in oms if o["title"] == title]
    if len(hits) != 1:
        raise SystemExit(f"expected one outcome titled {title!r}, found {len(hits)}")
    return hits[0]


def read_record():
    raw = (DOCS / "NCT04607668_v2.json").read_bytes()
    d = json.loads(raw)
    assert d["protocolSection"]["identificationModule"]["nctId"] == NCT_INDEX
    st = d["protocolSection"]["statusModule"]
    oms = d["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
    bor = outcome(oms, "Best Overall Response (BOR)")
    orr = outcome(oms, "Objective Response Rate (ORR)")
    den = {c["groupId"]: int(c["value"]) for c in bor["denoms"][0]["counts"]}
    assert bor["denoms"][0]["units"] == "Participants"
    vals = {}
    for cl in bor["classes"]:
        assert len(cl["categories"]) == 1
        for m in cl["categories"][0]["measurements"]:
            vals[(cl["title"], m["groupId"])] = m["value"]
    assert [cl["title"] for cl in bor["classes"]] == CATS
    orr_vals = {m["groupId"]: float(m["value"]) for cl in orr["classes"] for c in cl["categories"]
                for m in c["measurements"]}
    orr_den = {c["groupId"]: int(c["value"]) for c in orr["denoms"][0]["counts"]}
    misc = d.get("derivedSection", {}).get("miscInfoModule", {})
    docs = d.get("documentSection", {}).get("largeDocumentModule", {}).get("largeDocs", [])
    return dict(raw_sha=sha(raw), bor=bor, orr=orr, den=den, vals=vals, orr_vals=orr_vals, orr_den=orr_den,
                status=st, version_holder=misc.get("versionHolder"),
                first_qc_comments_posted=misc.get("submissionTracking", {}).get("firstMcpInfo", {})
                .get("postDateStruct", {}).get("date"),
                sap_doc=[x for x in docs if x.get("filename") == "SAP_001.pdf"])


def read_table_s2():
    z = zipfile.ZipFile(DOCS / "PMC11708780_supplementary.zip")
    b = z.read("pkae116_supplementary_data.docx")
    dz = zipfile.ZipFile(io.BytesIO(b))
    body = ET.fromstring(dz.read("word/document.xml")).find(W + "body")
    els = list(body)
    title_i = None
    for i, el in enumerate(els):
        if el.tag == W + "p":
            t = "".join(x.text or "" for x in el.iter(W + "t"))
            if t.startswith("Supplementary Table 2."):
                title_i, title = i, t
                break
    if title_i is None:
        raise SystemExit("Supplementary Table 2 not found in the docx")
    tbl = next(el for el in els[title_i + 1:] if el.tag == W + "tbl")
    rows = []
    for tr in tbl.iter(W + "tr"):
        rows.append(["".join(x.text or "" for x in tc.iter(W + "t")).strip() for tc in tr.findall(W + "tc")])
    header = rows[0]
    m = [re.search(r"n = (\d+)", h) for h in header[1:]]
    ns = [int(x.group(1)) for x in m]
    cell = re.compile(r"^(\d+)(?: \((\d+(?:\.\d+)?)\))?$")
    section, out = None, {}
    for r in rows[1:]:
        if r[0].endswith("n (%)"):
            section = "confirmed" if r[0].startswith("Confirmed") else "unconfirmed"
            continue
        parsed = []
        for c in r[1:3]:
            mm = cell.match(c)
            if not mm:
                raise SystemExit(f"unparsed Table S2 cell {c!r}")
            parsed.append((int(mm.group(1)), float(mm.group(2)) if mm.group(2) else None))
        out[(section, r[0])] = parsed
    return dict(docx_sha=sha(b), title=title, ns=ns, rows=out)


def sap_passages():
    pdf = DOCS / "SAP_001.pdf"
    exe = shutil.which("pdftotext")
    if exe is None:
        raise SystemExit("pdftotext (poppler) is required")
    txt = subprocess.run([exe, "-layout", str(pdf), "-"], check=True, capture_output=True, text=True).stdout
    pages = txt.split("\f")
    flat = [re.sub(r"\s+", " ", p) for p in pages]
    want = {
        "exclusive": "BOR categorizes a patient’s tumor response status into one of following mutually exclusive "
                     "categories per RECIST v1.1: Complete Response (CR), Partial Response (PR), Stable Disease (SD), "
                     "PD, and Not Evaluable (NE).",
        "tabulation": "Tumor response status classified by BOR will be tabulated by treatment group with the number "
                      "and percentage of patients in each category of CR, PR, stable disease (SD), PD, or not "
                      "evaluable (NE), where the percentages are calculated based on the number of patients in the RE "
                      "population for the respective group.",
    }
    found = {}
    for k, s in want.items():
        hits = [i for i, p in enumerate(flat) if s in p]
        if len(hits) != 1:
            raise SystemExit(f"SAP passage {k!r} found on {len(hits)} pages")
        i = hits[0]
        printed = re.search(r"G1 Therapeutics (\d+) CONFIDENTIAL", flat[i])
        found[k] = dict(quote=s, pdf_page=i + 1, printed_page=int(printed.group(1)) if printed else None)
    return dict(sap_sha=sha(pdf.read_bytes()), passages=found, n_pdf_pages=len(pages) - (pages[-1].strip() == ""))


def paper_sentence():
    x = re.sub(r"[\u2009\u00a0\u202f]", " ", (DOCS / "PMC11708780.xml").read_text())  # thin spaces as spaces
    s = ("Among patients evaluable for response (trilaciclib, n = 137; placebo, n = 140), the confirmed ORR (95% CI) "
         "was 41.6% (33.3% to 50.3%) in the trilaciclib group vs 57.1% (48.5% to 65.5%) in the placebo group")
    if s not in x:
        raise SystemExit("ORR sentence not found in the trial report")
    mentions_registry = bool(re.search(r"ClinicalTrials\.gov", x))
    return dict(orr_sentence=s, mentions_clinicaltrials_gov=mentions_registry)


def siblings():
    d = json.load(open(DOCS / "trilaciclib_with_results.json"))
    if d.get("nextPageToken"):
        raise SystemExit("trilaciclib query has more than one page")
    pat = re.compile(r"best overall|tumou?r response|best response", re.I)
    rows = []
    for s in d["studies"]:
        n = s["protocolSection"]["identificationModule"]["nctId"]
        for i, o in enumerate(s.get("resultsSection", {}).get("outcomeMeasuresModule", {}).get("outcomeMeasures", [])):
            t = o["title"]
            if pat.search(t) and "duration" not in t.lower():
                rows.append(dict(nct=n, idx=i, title=t, unit=o.get("unitOfMeasure") or "", paramType=o.get("paramType")
                                 or ""))
    rows.sort(key=lambda r: (r["nct"], r["idx"]))
    return len(d["studies"]), rows


def main():
    RES.mkdir(parents=True, exist_ok=True)
    rec = read_record()
    s2 = read_table_s2()
    sap = sap_passages()
    paper = paper_sentence()
    n_trila, sib = siblings()

    den = rec["den"]
    out_rows, matches = [], 0
    sums = {}
    for g, arm in ARMS.items():
        col = 0 if arm == "trilaciclib" else 1
        assert s2["ns"][col] == den[g]
        tot = 0
        for c in CATS:
            v = rec["vals"][(c, g)]
            assert re.fullmatch(r"\d+", v), v
            v = int(v)
            tot += v
            cnt, pct = s2["rows"][("unconfirmed", c)][col]
            matches += (cnt == v)
            out_rows.append(dict(arm=arm, category=c, registry_value=v, N=den[g], table_s2_count=cnt,
                                 table_s2_pct="" if pct is None else f"{pct:.1f}", value_over_N_pct=f"{100 * v / den[g]:.1f}",
                                 match=int(cnt == v)))
        sums[arm] = tot
    with open(RES / "preserve1_bor.tsv", "w") as f:
        cols = list(out_rows[0])
        f.write("\t".join(cols) + "\n")
        for r in out_rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")

    conf = {}
    for arm, col in (("trilaciclib", 0), ("placebo", 1)):
        cr = s2["rows"][("confirmed", "Confirmed complete response")][col][0]
        pr = s2["rows"][("confirmed", "Confirmed partial response")][col][0]
        conf[arm] = cr + pr
    g_of = {v: k for k, v in ARMS.items()}
    arm_stats = {}
    for arm in ARMS.values():
        g = g_of[arm]
        N = den[g]
        v = {c: int(rec["vals"][(c, g)]) for c in CATS}
        crpr = v["Complete response"] + v["Partial response"]
        arm_stats[arm] = dict(
            N=N, values=[v[c] for c in CATS], sum=sums[arm],
            pr_as_labelled=v["Partial response"], pr_count_over_N=100 * v["Partial response"] / N,
            crpr_as_labelled=crpr, crpr_count_over_N=100 * crpr / N,
            sd_as_labelled=v["Stable disease"], sd_count_over_N=100 * v["Stable disease"] / N,
            dcr_as_labelled=crpr + v["Stable disease"],
            confirmed_crpr=conf[arm], confirmed_orr=100 * conf[arm] / N,
            registry_orr=rec["orr_vals"][g], registry_orr_N=rec["orr_den"][g],
            gap_crpr_labelled_vs_confirmed=crpr - rec["orr_vals"][g],
            gap_pr_labelled_vs_count=v["Partial response"] - 100 * v["Partial response"] / N)
        assert abs(arm_stats[arm]["confirmed_orr"] - rec["orr_vals"][g]) < 0.05 + 1e-9

    # Alternative explanation A1: five exclusive, exhaustive categories printed as whole-number percentages must sum
    # to 100 within rounding (at most 5 x 0.5 = 2.5), whatever the denominator.
    a1 = {arm: dict(sum=arm_stats[arm]["sum"], max_rounding_gap=2.5,
                    attainable_as_percentages=abs(arm_stats[arm]["sum"] - 100) <= 2.5) for arm in arm_stats}
    st = rec["status"]
    first_post = st["resultsFirstPostDateStruct"]["date"]
    ts = json.load(open(DOCS / "ctgov_version.json"))["dataTimestamp"]
    years_public = (dt.date.fromisoformat(ts[:10]) - dt.date.fromisoformat(first_post)).days / 365.25
    out = dict(
        record_sha256=rec["raw_sha"], api_data_timestamp=ts,
        bor_title=rec["bor"]["title"], bor_unit=rec["bor"]["unitOfMeasure"], bor_paramType=rec["bor"]["paramType"],
        bor_type=rec["bor"]["type"], bor_population=rec["bor"]["populationDescription"],
        orr_unit=rec["orr"]["unitOfMeasure"],
        n_values=2 * len(CATS), n_match_table_s2=matches, arms=arm_stats, a1_sum_test=a1,
        results_first_submitted=st["resultsFirstSubmitDate"], first_qc_comments_posted=rec["first_qc_comments_posted"],
        results_qc_date=st["resultsFirstSubmitQcDate"], results_first_posted=first_post,
        last_update_submitted=st["lastUpdateSubmitDate"], last_update_posted=st["lastUpdatePostDateStruct"]["date"],
        version_holder=rec["version_holder"], unchanged_since_first_post=st["lastUpdatePostDateStruct"]["date"] == first_post,
        years_public_at_data_timestamp=years_public,
        sap_doc_listed=[dict(label=x.get("label"), date=x.get("date")) for x in rec["sap_doc"]],
        table_s2=dict(docx_sha256=s2["docx_sha"], title=s2["title"], ns=s2["ns"]),
        sap=sap, paper=paper,
        trilaciclib_records_with_results=n_trila,
        trilaciclib_other_response_outcomes=[r for r in sib if r["nct"] != NCT_INDEX],
    )
    other = out["trilaciclib_other_response_outcomes"]
    out["trilaciclib_other_n_outcomes"] = len(other)
    out["trilaciclib_other_n_records"] = len({r["nct"] for r in other})
    out["trilaciclib_other_n_participant_unit"] = sum(r["unit"].lower() == "participants" for r in other)
    with open(RES / "trilaciclib_siblings.tsv", "w") as f:
        f.write("nct\tidx\ttitle\tunit\tparamType\n")
        for r in sib:
            f.write(f"{r['nct']}\t{r['idx']}\t{r['title']}\t{r['unit']}\t{r['paramType']}\n")
    with open(RES / "preserve1.json", "w") as f:
        json.dump(out, f, indent=1, sort_keys=True, ensure_ascii=False)
    print(json.dumps({k: out[k] for k in ("bor_unit", "n_match_table_s2", "arms", "a1_sum_test",
                                          "unchanged_since_first_post", "years_public_at_data_timestamp",
                                          "trilaciclib_other_n_outcomes", "trilaciclib_other_n_records",
                                          "trilaciclib_other_n_participant_unit")}, indent=1))


if __name__ == "__main__":
    main()
