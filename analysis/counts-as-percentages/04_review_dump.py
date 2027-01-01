"""Write a plain-text dump of every sampled measure (the 13 flagged measures other than PRESERVE 1 and 20 unflagged
percentage measures; results/samples.tsv) for reading: the measure in full, then every other outcome measure
of the same record in brief. The readings, made by a large language model (Claude Opus 5.5, Anthropic), are recorded
in adjudication.tsv.

Inputs : results/samples.tsv, DATA/counts-as-percentages/raw_ctgov/
Outputs: results/review_flagged.txt, results/review_unflagged.txt
"""
import csv

from common import RAW, RES, iter_pages, pick_denom


def fmt_value(m):
    """One group's value with its dispersion bounds and comment, where the record gives them."""
    out = f"{m['groupId']}={m.get('value')}"
    extra = [f"{k}={m[k]}" for k in ("spread", "lowerLimit", "upperLimit") if m.get(k) is not None]
    if m.get("comment"):
        extra.append("comment: " + " ".join(m["comment"].split()))
    return out + (" (" + "; ".join(extra) + ")" if extra else "")


def fmt_measure(o, full=True):
    lines = [f"  title: {o.get('title', '')}", f"  type: {o.get('type', '')}  paramType: {o.get('paramType', '')}  "
             f"unit: {o.get('unitOfMeasure', '')}  dispersion: {o.get('dispersionType', '')}"]
    if full:
        for k in ("description", "populationDescription", "timeFrame"):
            if o.get(k):
                lines.append(f"  {k}: {' '.join(o[k].split())}")
        for g in o.get("groups", []):
            lines.append(f"  group {g['id']}: {g.get('title', '')} | {' '.join((g.get('description') or '').split())[:300]}")
    den = pick_denom(o.get("denoms"))
    lines.append("  denominators: " + ", ".join(f"{g}={v:g}" if v is not None else f"{g}=NA" for g, v in sorted(den.items())))
    for cl in o.get("classes") or []:
        cden = pick_denom(cl.get("denoms")) if cl.get("denoms") else {}
        ctitle = cl.get("title") or ""
        if cden:
            ctitle += "  [class N: " + ", ".join(f"{g}={v:g}" for g, v in sorted(cden.items()) if v is not None) + "]"
        lines.append(f"  class: {ctitle}")
        for c in cl.get("categories") or []:
            vals = ", ".join(fmt_value(m) for m in sorted(c.get("measurements") or [], key=lambda m: m["groupId"]))
            lines.append(f"    category: {c.get('title') or '-'}: {vals}")
    return lines


def main():
    samples = list(csv.DictReader(open(RES / "samples.tsv"), delimiter="\t"))
    want = {s["nct"] for s in samples}
    recs = {}
    for _, d in iter_pages(RAW):
        for s in d["studies"]:
            n = s["protocolSection"]["identificationModule"]["nctId"]
            if n in want and n not in recs:
                recs[n] = s
    for kind in ("flagged", "unflagged"):
        out = []
        for smp in [x for x in samples if x["sample"] == kind]:
            s = recs[smp["nct"]]
            ps = s["protocolSection"]
            oms = s["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
            i = int(smp["idx"])
            out.append("=" * 100)
            out.append(f"{kind} k={smp['k']}  {smp['nct']}  measure {i}  | {ps['identificationModule'].get('briefTitle', '')}")
            refs = [r for r in ps.get("referencesModule", {}).get("references", []) or [] if r.get("type") in ("RESULT", "DERIVED")]
            for r in refs:
                out.append(f"  reference ({r.get('type')}): PMID {r.get('pmid', '-')} | {(r.get('citation') or '')[:200]}")
            out.append("SAMPLED MEASURE")
            out.extend(fmt_measure(oms[i], full=True))
            out.append("OTHER MEASURES OF THE RECORD")
            for j, o in enumerate(oms):
                if j != i:
                    out.append(f" [{j}]")
                    out.extend(fmt_measure(o, full=False))
        (RES / f"review_{kind}.txt").write_text("\n".join(out) + "\n")
        print(f"wrote review_{kind}.txt ({len(out)} lines)")


if __name__ == "__main__":
    main()
