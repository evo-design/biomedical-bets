"""Fetch population and phenotype records for EBF3 from public web APIs (cached; existing files are kept).

  gnomAD v4.1 GraphQL API      the c.781+1/+2 substitutions (all samples and the non-UK Biobank subset), and every
                               EBF3 variant with exome and genome allele counts and filters (gene query)
  All of Us data browser       variant details for the c.781+1/+2 substitutions; all variants in windows around each
                               EBF3 MANE splice site (short-read genomes, public tier)
  Genebass (UK Biobank exomes) variant QC for EBF3, gene-level pLoF burden results, variant-level results for
                               hereditary ataxia (G11), and the phenotype catalog
  AZ PheWAS portal             variant-level results for c.781+1G>T and gene-level collapsing results for EBF3

Raw responses are saved as JSON. The core gnomAD gene query must succeed; other failures are written into the
saved response and reported by 04_population.py when it needs the missing value.
"""
import gzip
import json
import time
import urllib.error
import urllib.parse
import urllib.request

from common import POP, ANNOT, MANE_TX

UA = "research-client/1.0 (generic)"
POP.mkdir(parents=True, exist_ok=True)
ANNOT.mkdir(parents=True, exist_ok=True)


def http(url, data=None, headers=None, timeout=300):
    h = {"User-Agent": UA}
    h.update(headers or {})
    req = urllib.request.Request(url, data=data, headers=h)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            b, st = r.read(), r.status
    except urllib.error.HTTPError as e:
        b, st = e.read(), e.code
    if b[:2] == b"\x1f\x8b":
        b = gzip.decompress(b)
    return st, b.decode("utf8", "replace")


def need(name):
    p = POP / name
    if p.exists() and p.stat().st_size > 0:
        print("have", p)
        return None
    print("fetch", p, flush=True)
    return p


VARS = [f"10-129873451-C-{a}" for a in "ATG"] + [f"10-129873450-A-{a}" for a in "TGC"]

# Ensembl gene record with exon coordinates of every transcript (for the 32 MANE splice sites)
p = ANNOT / "ens_EBF3.json"
if not p.exists():
    st, txt = http("https://rest.ensembl.org/lookup/id/ENSG00000108001?expand=1;content-type=application/json")
    if st != 200:
        raise SystemExit(f"Ensembl lookup failed: {st}")
    p.write_text(txt)

# gnomAD v4.1
API = "https://gnomad.broadinstitute.org/api"


def gq(query, variables=None):
    st, txt = http(API, json.dumps({"query": query, "variables": variables or {}}).encode(),
                   {"Content-Type": "application/json"})
    time.sleep(3)
    return st, json.loads(txt)


SEQ = "ac an homozygote_count filters populations{ id ac an }"
p = need("gnomad_variants.json")
if p:
    VQ = ("query($v:String!){ variant(variantId:$v, dataset:gnomad_r4){ variant_id flags exome{ %s } genome{ %s } "
          "transcript_consequences{ transcript_id gene_symbol major_consequence hgvsc lof lof_flags lof_filter "
          "is_mane_select } } }") % (SEQ, SEQ)
    res = {}
    for vid in VARS:
        st, r = gq(VQ, {"v": vid})
        res[vid] = {"http": st, "resp": r}
    json.dump(res, open(p, "w"), indent=1)
p = need("gnomad_non_ukb.json")
if p:
    res = {}
    for vid in VARS:
        st, r = gq("query($v:String!){ variant(variantId:$v, dataset:gnomad_r4_non_ukb){ variant_id "
                   "exome{ ac an filters populations{ id ac an } } genome{ ac an filters } } }", {"v": vid})
        res[vid] = {"http": st, "resp": r}
    json.dump(res, open(p, "w"), indent=1)
p = need("gnomad_gene_EBF3.json")
if p:
    GQ = ('query{ gene(gene_symbol:"EBF3", reference_genome:GRCh38){ gene_id canonical_transcript_id '
          "mane_select_transcript{ ensembl_id refseq_id } gnomad_constraint{ exp_lof obs_lof oe_lof oe_lof_lower "
          "oe_lof_upper pli } variants(dataset:gnomad_r4){ variant_id pos ref alt consequence transcript_id hgvsc "
          "hgvsp lof lof_flags lof_filter flags exome{ ac an filters populations{ id ac } } "
          "genome{ ac an filters populations{ id ac } } } } }")
    st, r = gq(GQ)
    if not (r.get("data") or {}).get("gene"):
        raise SystemExit(f"gnomAD gene query failed: {st} {json.dumps(r)[:500]}")
    json.dump({"http": st, "resp": r}, open(p, "w"), indent=1)

# All of Us public data browser
p = need("aou_variant_details.json")
if p:
    res = {}
    for vid in VARS:
        st, txt = http("https://public.api.researchallofus.org/v1/genomics/variant-details/" + vid)
        res[vid] = {"http": st, "body": txt}
        time.sleep(3)
    json.dump(res, open(p, "w"), indent=1)
p = need("aou_splice_windows.json")
if p:
    d = json.load(open(ANNOT / "ens_EBF3.json"))
    ex = [t for t in d["Transcript"] if t["id"] == MANE_TX][0]["Exon"]
    ex = sorted([(e["start"], e["end"]) for e in ex], key=lambda x: -x[0])  # transcript order (minus strand)
    wins = []
    for i, (s, e) in enumerate(ex):
        if i > 0:
            wins.append((f"acceptor_exon{i + 1}", e + 1, e + 2))
        if i < len(ex) - 1:
            wins.append((f"donor_exon{i + 1}", s - 2, s - 1))
    wins.append(("short_donor_exon8", 129873477, 129873478))
    res = {"windows": wins, "resp": {}}
    for name, a, b in wins:
        q = f"chr10:{a - 3}-{b + 3}"
        st, txt = http("https://public.api.researchallofus.org/v1/genomics/search-variants",
                       json.dumps({"query": q, "pageNumber": 1, "rowCount": 200}).encode(),
                       {"Content-Type": "application/json"}, timeout=120)
        if st != 200:
            raise SystemExit(f"All of Us window query failed: {name} {st}")
        items = json.loads(txt)["items"]
        if not items:
            print("WARNING: empty All of Us window", name, q, flush=True)
        res["resp"][name] = {"query": q, "items": items}
        time.sleep(3)
    json.dump(res, open(p, "w"))

# Genebass (slow API; long timeouts)
GB = "https://main.genebass.org/api"
p = need("genebass.json")
if p:
    gb = {}
    st, txt = http(f"{GB}/gene/ENSG00000108001/variant-qc", timeout=900)
    gb["variant-qc"] = {"http": st, "body": txt}
    for bs in ["pLoF"]:
        st, txt = http(f"{GB}/phewas/ENSG00000108001?burdenSet={urllib.parse.quote(bs)}", timeout=900)
        gb[f"phewas|{bs}"] = {"http": st, "body": txt}
        time.sleep(3)
    # Variant-level association results for hereditary ataxia (G11); 04_population.py uses them to list the
    # high-confidence pLoF variants that enter the burden test.
    ATAXIA = "icd_first_occurrence-131014-both_sexes--"
    st, txt = http(f"{GB}/gene/ENSG00000108001/variant-associations/{ATAXIA}", timeout=900)
    if st != 200:
        raise SystemExit(f"Genebass variant associations failed: {ATAXIA} {st}")
    gb[ATAXIA] = {"http": st, "body": txt}
    json.dump(gb, open(p, "w"))
p = need("genebass_phenotypes.json.gz")
if p:
    st, txt = http(f"{GB}/phenotypes", timeout=900)
    if st != 200:
        raise SystemExit(f"Genebass phenotype catalog failed: {st}")
    open(p, "wb").write(gzip.compress(txt.encode(), mtime=0))

# AZ PheWAS portal (shows associations with P <= 0.01 for variants, P <= 0.1 for genes)
AZ = "https://azphewas.com/api"
p = need("az_phewas.json")
if p:
    az = {}
    st, txt = http(f"{AZ}/variants/v1/variants/10-129873451-C-A")
    az["lookup"] = {"http": st, "body": txt}
    uuid = json.loads(txt)["data"]["variant_id"]
    st, txt = http(f"{AZ}/variants/v1/variants/{uuid}/datasets")
    az["datasets"] = {"http": st, "body": txt}
    for V in [d["version_id"] for d in json.loads(txt)["data"]]:
        st, txt = http(f"{AZ}/datasets/v1/{V}/collapsing_models")
        for cm in [c["id"] for c in json.loads(txt)["data"] if c.get("kind") == "variant_level"]:
            for trait in ["binary", "continuous"]:
                u = (f"{AZ}/vlr/v1/{V}/variant/{uuid}/associations/{trait}?collapsing_model_ids={cm}"
                     "&min_pvalue=0&max_pvalue=1")
                st, txt = http(u, timeout=240)
                az[f"{V}|{cm}|{trait}"] = {"http": st, "body": txt}
                time.sleep(2)
    json.dump(az, open(p, "w"), indent=1)
p = need("az_gene_EBF3.json")
if p:
    res = {}
    for V in ["6319c068-fd59-46d8-85ee-82d82482eb14", "ba08a93f-501e-44e6-a332-98ce2f852279"]:
        st, txt = http(f"{AZ}/datasets/v1/{V}/collapsing_models", headers={"Accept": "application/json"})
        if st != 200:
            raise SystemExit(f"AZ collapsing models failed: {V} {st}")
        cms = {m["name"]: m["id"] for m in json.loads(txt)["data"]}
        res[V + "|models"] = cms
        for name in ["ptv", "ptvraredmg"]:
            for trait in ["binary", "continuous"]:
                u = (f"{AZ}/glr/v1/{V}/gene/EBF3/associations/{trait}?collapsing_model_ids={cms[name]}"
                     "&min_pvalue=0&max_pvalue=1")
                st, txt = http(u, headers={"Accept": "application/json"})
                res[f"{V}|{name}|{trait}"] = {"http": st, "body": txt}
                time.sleep(3)
    json.dump(res, open(p, "w"))
print("done")
