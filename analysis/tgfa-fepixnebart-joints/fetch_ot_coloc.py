"""Query the Open Targets Platform GraphQL API for colocalizations between TGFA QTLs and GWAS credible sets at the locus.

Usage: python3 fetch_ot_coloc.py OUT_PREFIX        (writes OUT_PREFIX.tsv and OUT_PREFIX.meta.json)

Seeds: every credible set (GWAS or QTL) that contains one of five variants at the TGFA osteoarthritis locus. Pairs: all
colocalizations of the seed GWAS credible sets with TGFA QTL credible sets, plus all colocalizations of the seed TGFA
QTL credible sets with any GWAS credible set. For each pair the sign is taken at the shared credible-set variant with
the largest product of posterior probabilities: own_sign = sign(GWAS beta x QTL beta). The cached copy used for the
page was retrieved on December 26, 2026 (Open Targets data version 26.09); the API serves the current release, so a
fresh query may return a somewhat different set of pairs. The data version is queried before and after the fetch
(the run stops if it changes) and written to the meta file; 01_ot_signs.py checks it.
"""
import csv
import json
import sys
import time
import urllib.request

API = "https://api.platform.opentargets.org/api/v4/graphql"
GENE = "ENSG00000163235"  # TGFA
SEEDS = ["rs3771501", "rs7571789", "rs2862851", "rs3755381", "rs11466225"]
out = sys.argv[1]


def q(query, var=None, tries=6):
    last = None
    for i in range(tries):
        try:
            req = urllib.request.Request(API, data=json.dumps({"query": query, "variables": var or {}}).encode(),
                                         headers={"Content-Type": "application/json", "User-Agent": "bb-analysis"})
            with urllib.request.urlopen(req, timeout=120) as r:
                j = json.loads(r.read().decode())
            if "errors" in j:
                raise RuntimeError(j["errors"])
            return j["data"]
        except Exception as e:  # network flakiness: retry with backoff, then fail loudly
            last = e
            print("retry", i, repr(e)[:200], flush=True)
            time.sleep(2 * 2 ** i)
    raise RuntimeError(f"query failed after {tries} tries: {last!r}")


def version():
    v = q("{meta{dataVersion{year month}}}")["meta"]["dataVersion"]
    return f"{v['year']}.{v['month']}"


v0 = version()
print("Open Targets data version", v0, flush=True)
vids = []
for rs in SEEDS:
    h = q('query($s:String!){search(queryString:$s, entityNames:["variant"]){hits{id}}}', {"s": rs})["search"]["hits"]
    if not h:
        raise RuntimeError(f"no Open Targets variant for {rs}")
    vids.append(h[0]["id"])
    print(rs, "->", h[0]["id"], flush=True)


def tg(r):
    return ((r.get("study") or {}).get("target") or {}).get("id")


CSF = ("studyLocusId studyId studyType qtlGeneId beta pValueMantissa pValueExponent variant{id rsIds} "
       "study{traitFromSource projectId nSamples pubmedId condition biosample{biosampleName} diseases{id name} "
       "target{id approvedSymbol}}")
cs = {}
for v in vids:
    idx = 0
    while True:
        d = q('query($v:String!,$i:Int!){variant(variantId:$v){credibleSets(page:{index:$i,size:100}){count rows{'
              + CSF + '}}}}', {"v": v, "i": idx})
        rows = d["variant"]["credibleSets"]["rows"]
        for r in rows:
            cs[r["studyLocusId"]] = r
        if len(rows) < 100:
            break
        idx += 1
gw = [k for k, r in cs.items() if r["studyType"] == "gwas"]
qt = [k for k, r in cs.items() if r["studyType"] != "gwas" and tg(r) == GENE]
print("seed credible sets", len(cs), "gwas", len(gw), "TGFA qtl", len(qt), flush=True)


def colocs(slid):
    res, idx = [], 0
    while True:
        d = q('query($s:String!,$i:Int!){credibleSet(studyLocusId:$s){colocalisation(page:{index:$i,size:100}){count '
              'rows{h3 h4 clpp colocalisationMethod betaRatioSignAverage rightStudyType numberColocalisingVariants '
              'otherStudyLocus{' + CSF + '}}}}}', {"s": slid, "i": idx})
        rows = d["credibleSet"]["colocalisation"]["rows"]
        res += rows
        if len(rows) < 100:
            break
        idx += 1
    return res


pairs = {}
for k in gw:
    for r in colocs(k):
        o = r["otherStudyLocus"]
        if o and tg(o) == GENE:
            pairs[(k, o["studyLocusId"], r["colocalisationMethod"])] = dict(r, gwas=cs[k], qtl=o)
for k in qt:
    for r in colocs(k):
        o = r["otherStudyLocus"]
        if o and o["studyType"] == "gwas":
            cs.setdefault(o["studyLocusId"], o)
            pairs.setdefault((o["studyLocusId"], k, r["colocalisationMethod"]), dict(r, gwas=o, qtl=cs[k]))
print("pairs", len(pairs), flush=True)

loc_cache = {}


def locus(slid):
    if slid not in loc_cache:
        rows, idx = [], 0
        while True:
            d = q('query($s:String!,$i:Int!){credibleSet(studyLocusId:$s){locus(page:{index:$i,size:500}){count '
                  'rows{variant{id} beta posteriorProbability}}}}', {"s": slid, "i": idx})
            rr = d["credibleSet"]["locus"]["rows"]
            rows += rr
            if len(rr) < 500:
                break
            idx += 1
        loc_cache[slid] = {r["variant"]["id"]: (r["beta"], r["posteriorProbability"]) for r in rows}
    return loc_cache[slid]


out_rows = []
for (g, qq, m), r in pairs.items():
    gl, ql = locus(g), locus(qq)
    shared = [(v, gl[v], ql[v]) for v in set(gl) & set(ql) if gl[v][0] is not None and ql[v][0] is not None]
    if shared:
        v, (gb, gp), (qb, qp) = max(shared, key=lambda x: (x[1][1] or 0) * (x[2][1] or 0))
        own = 1 if gb * qb > 0 else -1
    else:
        v = gb = qb = own = None
    G, Q = r["gwas"], r["qtl"]
    gs, qs = G.get("study") or {}, Q.get("study") or {}
    out_rows.append(dict(
        gwas_slid=g, qtl_slid=qq, method=m, h4=r["h4"], h3=r["h3"], clpp=r["clpp"],
        betaRatioSignAverage=r["betaRatioSignAverage"], rightStudyType=r["rightStudyType"], qtl_type=Q["studyType"],
        qtl_project=qs.get("projectId"), qtl_biosample=(qs.get("biosample") or {}).get("biosampleName"),
        qtl_condition=qs.get("condition"), qtl_study=Q["studyId"], gwas_study=G["studyId"],
        gwas_trait=gs.get("traitFromSource"), gwas_n=gs.get("nSamples"), gwas_pmid=gs.get("pubmedId"),
        gwas_project=gs.get("projectId"), gwas_lead=G["variant"]["id"], gwas_beta_lead=G["beta"],
        gwas_p=(G["pValueMantissa"] or 0) * 10 ** (G["pValueExponent"] or 0), qtl_lead=Q["variant"]["id"],
        qtl_beta_lead=Q["beta"], shared_variant=v, shared_gwas_beta=gb, shared_qtl_beta=qb, n_shared=len(shared),
        own_sign=own))
if not out_rows:
    raise SystemExit("no colocalization pairs found for TGFA")
with open(out + ".tsv", "w") as f:
    w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(out_rows)
if version() != v0:
    raise RuntimeError("Open Targets data version changed during the fetch")
json.dump({"seeds": dict(zip(SEEDS, vids)), "n_cs": len(cs), "n_pairs": len(pairs), "data_version": v0},
          open(out + ".meta.json", "w"))
print("wrote", len(out_rows))
