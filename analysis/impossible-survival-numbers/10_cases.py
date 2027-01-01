#!/usr/bin/env python3
"""Step 10: case studies traced into trial reports, drug labels, and regulatory assessment reports.

Every printed value used here is read by this script from the registry snapshot or from the text layer of a public
document (pdftotext), and the script stops if a value is not found where it is expected. The one exception is the
ASCENT-04 forest plot (EMA report page 95, Figure 38), which is an image: its value is transcribed in
cases_transcribed.tsv, and the arithmetic uses the text layer of Figure 39 on page 96.

Cases:
- CheckMate 066 (NCT01721772): overall survival rates (outcome measure 9) whose 6- and 12-month cells equal the
  progression-free survival table (outcome measure 3), then rise; outcome measure 6 and the trial report give other
  12-month values.
- IMpower150 (NCT02366143): the US label prints an overall survival hazard ratio of 0.84 with an interval whose
  log-scale center is 0.88, the value printed by the EMA report for the same comparison and cutoff; the registry
  record prints the final analysis, whose estimate, interval, and p-value agree.
- SWOG S1826 (NCT03907488): the discussion of the EMA report pairs the final overall survival interval with death
  counts too few for its width (Table 16 pairs the same interval with 26 deaths), and Table 35 prints 9/486 deaths
  as 1.0%.
- ASCENT-04 (NCT05382286): the EMA forest plot prints a median not reached for a group in which more than half
  died according to the Kaplan-Meier figure of the same analysis.

Inputs: the registry frames, DATA/<slug>/documents/ (fetch_data.sh), cases_transcribed.tsv.
Output: results/cases.json.
"""
import csv
import json
import math
import re
import subprocess

from scipy.stats import norm

from common import A, RES, D, iter_frame, outcome_measures, hr_info_bound, z_for

DOCS = D / "documents"
Z = z_for(95)


def page_text(pdf, page):
    return subprocess.run(["pdftotext", "-layout", "-f", str(page), "-l", str(page), str(DOCS / pdf), "-"],
                          check=True, capture_output=True, text=True).stdout


def find_page(pdf, pattern, pages):
    for p in pages:
        if re.search(pattern, page_text(pdf, p)):
            return p
    raise SystemExit(f"{pdf}: pattern {pattern!r} not found on pages {pages[0]}-{pages[-1]}")


def need(rx, text, what):
    m = re.search(rx, text, re.S)
    if not m:
        raise SystemExit(f"not found: {what}")
    return m


def record(nct):
    for fr in ("primary", "secondary"):
        for st in iter_frame(fr):
            if st["protocolSection"]["identificationModule"]["nctId"] == nct:
                return st
    raise SystemExit(f"{nct} not in the frames")


def measure(st, title):
    oms = outcome_measures(st)
    hits = [i for i, om in enumerate(oms, start=1) if (om.get("title") or "").strip() == title]
    if len(hits) != 1:
        raise SystemExit(f"{len(hits)} measures titled {title!r}")
    return hits[0], oms[hits[0] - 1]


def cells(om):
    out = {}
    for cl in om["classes"]:
        for m in cl["categories"][0]["measurements"]:
            out[(cl.get("title") or "", m["groupId"])] = (m["value"], m.get("lowerLimit"), m.get("upperLimit"))
    return out


def checkmate066():
    st = record("NCT01721772")
    sm = st["protocolSection"]["statusModule"]
    i_pfs, pfs = measure(st, "Progression-free Survival (PFS) Rate")
    i_os, os_ = measure(st, "Overall Survival (OS) Rate")
    i_ext, ext = measure(st, "Overall Survival (OS) Rate Extended")
    cp, co, ce = cells(pfs), cells(os_), cells(ext)
    same_est, same_lim, n_est = 0, 0, 0
    for t_ext, t_pfs in (("6 months", "At 6 months"), ("12 months", "At 12 months")):
        for g in ("OG000", "OG001"):
            n_est += 1
            same_est += ce[(t_ext, g)][0] == cp[(t_pfs, g)][0]
            same_lim += (ce[(t_ext, g)][1] == cp[(t_pfs, g)][1]) + (ce[(t_ext, g)][2] == cp[(t_pfs, g)][2])
    rise = {g: round(float(ce[("18 months", g)][0]) - float(ce[("12 months", g)][0]), 1) for g in ("OG000", "OG001")}
    abstract = open(DOCS / "pubmed_checkmate066.xml").read()
    m = need(r"At 1 year, the overall rate of survival was (\d+\.\d)%.*?as compared with (\d+\.\d)%", abstract,
             "CheckMate 066 abstract 1-year survival")
    return dict(nct="NCT01721772", measure_os_extended=i_ext, measure_pfs=i_pfs, measure_os=i_os,
                results_first_posted=sm["resultsFirstPostDateStruct"]["date"],
                last_update_posted=sm["lastUpdatePostDateStruct"]["date"],
                os_extended={k[0] + "|" + k[1]: v for k, v in ce.items()},
                pfs={k[0] + "|" + k[1]: v for k, v in cp.items()},
                os={k[0] + "|" + k[1]: v for k, v in co.items()},
                identical_estimates=same_est, compared_estimates=n_est, identical_limits=same_lim,
                compared_limits=2 * n_est, rise_12_to_18=rise,
                report_1y_os=[float(m.group(1)), float(m.group(2))],
                os_measure_12m=[float(co[("At 12 months", "OG000")][0]), float(co[("At 12 months", "OG001")][0])],
                os_extended_description=(ext.get("description") or "")[:400])


def wald_p(h, l, u):
    s = math.log(u / l) / (2 * Z)
    return 2 * (1 - norm.cdf(abs(math.log(h)) / s))


def box(x, t=0.005):
    return (x - t, x + t)


def impower150():
    rx = r"Hazard ratio\d?\s*\(95% CI\).*?0\.78 \(0\.64, 0\.96\)\s+(\d\.\d\d) \((\d\.\d\d), (\d\.\d\d)\)"
    out = {}
    for name, pdf, pages in (("label_2018", "atezolizumab_label_2018.pdf", range(20, 40)),
                             ("label_2026", "atezolizumab_label_2026.pdf", range(50, 70))):
        p = find_page(pdf, r"Efficacy Results in ITT-WT Population in IMpower150", list(pages))
        t = page_text(pdf, p)
        m = need(rx, t, f"IMpower150 hazard ratio in {name}")
        pv = need(r"p-value.*?---\s+0\.016\d*.*?(0\.\d{4})", t, f"IMpower150 p-value in {name}")
        out[name] = dict(page=p, hr=[m.group(1), m.group(2), m.group(3)], p=pv.group(1))
    if out["label_2026"]["hr"] != out["label_2018"]["hr"]:
        raise SystemExit("the two US labels differ")
    p = find_page("ema_tecentriq_ii0007g.pdf", r"Table 17: Overview of Efficacy", list(range(40, 50)))
    t = page_text("ema_tecentriq_ii0007g.pdf", p)
    m = need(r"0\.78\s+(0\.\d\d)\s+Stratified Hazard Ratio \(95% CI\) a\s+---\s+\(0\.64, 0\.96\)\s+\((0\.\d\d), (\d\.\d\d)\)"
             r"\s+p-value \(log-rank\)\s+---\s+0\.0164\s+(0\.\d{4})", t, "IMpower150 EMA Table 17")
    out["ema"] = dict(page=p, hr=[m.group(1), m.group(2), m.group(3)], p=m.group(4))
    h, l, u = (float(x) for x in out["label_2018"]["hr"])
    he = float(out["ema"]["hr"][0])
    centers = [math.sqrt(a * b) for a in box(l) for b in box(u)]
    ps = [wald_p(x, a, b) for x in box(h) for a in box(l) for b in box(u)]
    pe = [wald_p(x, a, b) for x in box(he) for a in box(l) for b in box(u)]
    report = open(DOCS / "pubmed_impower150_final.xml").read()
    fm = need(r"hazard ratio&#xa0;= (0\.\d\d); 95% confidence interval: (0\.\d\d)-(\d\.\d\d)", report,
              "IMpower150 final analysis")
    out.update(center_range=[min(centers), max(centers)], p_if_label_hr=[min(ps), max(ps)],
               p_if_ema_hr=[min(pe), max(pe)], final_analysis=[fm.group(1), fm.group(2), fm.group(3)])
    # the registry record's arm A versus arm C analysis
    st = record("NCT02366143")
    i, om = measure(st, "Overall Survival (OS) in Arm A Versus Arm C in ITT-WT Population")
    an = om["analyses"]
    if len(an) != 1:
        raise SystemExit(f"NCT02366143 OM{i}: {len(an)} analyses")
    an = an[0]
    rh, rl, ru = an["paramValue"], an["ciLowerLimit"], an["ciUpperLimit"]
    out["registry"] = dict(nct="NCT02366143", measure=i, hr=[rh, rl, ru], p=an["pValue"],
                           center=math.sqrt(float(rl) * float(ru)), wald_p=wald_p(float(rh), float(rl), float(ru)),
                           results_first_posted=st["protocolSection"]["statusModule"]["resultsFirstPostDateStruct"]["date"])
    return out


def s1826():
    pdf = "ema_opdivo_vr0000304938.pdf"
    p_disc = find_page(pdf, r"\(5/496 events\) vs the BV-AVD arm \(12/498 events\)", list(range(60, 77)))
    t = page_text(pdf, p_disc)
    m = need(r"\((\d+)/(\d+) events\) vs the BV-AVD arm \((\d+)/(\d+) events\).*?hazard ratio of (0\.\d\d) "
             r"\(95% CI: (0\.\d\d), (\d\.\d\d)\)", t, "S1826 discussion")
    d1, n1, d0, n0 = (int(m.group(k)) for k in (1, 2, 3, 4))
    h, l, u = (float(m.group(k)) for k in (5, 6, 7))
    s_max, n_needed = hr_info_bound(l - 0.005, u + 0.01, d1 + d0, Z)
    p16 = find_page(pdf, r"Table 16\. Overall Survival", list(range(30, 45)))
    t16 = page_text(pdf, p16) + page_text(pdf, p16 + 1)
    m16 = need(r"# EVENTS / # SUBJECTS\s+(\d+)\s*\((\d\.\d)\)\s+(\d+) \((\d\.\d)\)\s+(\d+) \((\d\.\d)\)\s+(\d+) \((\d\.\d)\)"
               r"\s+(\d+) \((\d\.\d)\)\s+(\d+) \((\d\.\d)\)", t16, "S1826 Table 16 events")
    ev16 = [(int(m16.group(2 * k + 1)), m16.group(2 * k + 2)) for k in range(6)]
    m16h = need(r"HR \(A\)\s+(0\.\d\d)\s+(0\.\d\d)\s+(0\.\d\d)\s+\(95% CI\)\s+\((0\.\d\d), (\d\.\d\d)\)\s+\((0\.\d\d), "
                r"(\d\.\d\d)\)\s+\((0\.\d\d), (\d\.\d\d)\)", t16, "S1826 Table 16 hazard ratios")
    hr16 = [[m16h.group(1), m16h.group(4), m16h.group(5)], [m16h.group(2), m16h.group(6), m16h.group(7)],
            [m16h.group(3), m16h.group(8), m16h.group(9)]]
    p35 = find_page(pdf, r"Table 35\. Effects Table", list(range(65, 77)))
    t35 = page_text(pdf, p35)
    m35 = need(r"(\d+)/(\d+) \((\d\.\d)%\) vs (\d+)/(\d+)\s+.*?\((\d\.\d)%\), HR=(0\.\d\d) \((0\.\d\d),(\d\.\d\d)\)", t35,
               "S1826 Table 35")
    k1, nn1, pc1, k0, nn0, pc0 = (m35.group(i) for i in range(1, 7))
    # Table 16 percentages against the eligible (486, 483) and randomized (496, 498) denominators
    fit = {}
    for name, dens in (("eligible", (486, 483)), ("randomized", (496, 498))):
        fit[name] = sum(abs(100 * k / dens[j % 2] - float(pc)) <= 0.05 + 1e-9 for j, (k, pc) in enumerate(ev16))
    return dict(nct="NCT03907488", discussion_page=p_disc, deaths=[d1, d0], denominators=[n1, n0], hr=[h, l, u],
                widest_se=s_max, events_needed=math.ceil(n_needed), events_printed=d1 + d0,
                table16_page=p16, table16_events=ev16, table16_hr=hr16,
                table16_final_events=ev16[4][0] + ev16[5][0], table16_pct_fit=fit,
                table35_page=p35, table35=dict(n_avd=[int(k1), int(nn1), pc1], bv_avd=[int(k0), int(nn0), pc0],
                                               hr=[m35.group(7), m35.group(8), m35.group(9)]),
                table35_exact_pct=[100 * int(k1) / int(nn1), 100 * int(k0) / int(nn0)])


def ascent04():
    pdf = "ema_trodelvy_vr0000320818.pdf"
    p39 = find_page(pdf, r"Figure 39 KM Estimates of OS by Treatment and Trop 2", list(range(90, 100)))
    t = page_text(pdf, p39)
    # quartiles 1 and 2 are side by side, so their legends share text lines: the second match is quartile 2
    lines = t.splitlines()
    head = next(i for i, x in enumerate(lines) if "Quartile 1 [0, 224]" in x and "Quartile 2 [225, 279]" in x)
    row = next(x for x in lines[head:] if "TPC+Pembro" in x)
    hits = re.findall(r"TPC\+Pembro\s+(\d+) \((\d+)\)\s+(\d+\.\d\d|NR) \((\d+\.\d\d|NR), NR\)", row)
    if len(hits) != 2:
        raise SystemExit(f"ASCENT-04 Figure 39: {len(hits)} control legends on one line")
    n, d, med, lo = int(hits[1][0]), int(hits[1][1]), hits[1][2], hits[1][3]
    p38 = find_page(pdf, r"Figure 38 Forest Plot of OS Across Trop-2 H-score Subgroups", list(range(90, 100)))
    with open(A / "cases_transcribed.tsv") as f:
        tr = {r["key"]: r for r in csv.DictReader((x for x in f if not x.startswith("#")), delimiter="\t")}
    fig38 = tr["ascent04_fig38_q2_control_median"]
    if int(fig38["page"]) != p38:
        raise SystemExit("Figure 38 is not on the transcribed page")
    return dict(nct="NCT05382286", fig39_page=p39, fig38_page=p38, fig39_n=n, fig39_deaths=d,
                fig39_median=[med, lo, "NR"], fig38_median=fig38["value"],
                max_km_after_deaths=(n - d) / n)


def main():
    out = dict(checkmate066=checkmate066(), impower150=impower150(), s1826=s1826(), ascent04=ascent04())
    (RES / "cases.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1)[:5000])


if __name__ == "__main__":
    main()
