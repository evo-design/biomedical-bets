"""Download the public data used by analysis/capn2-human-knockouts (called by fetch_data.sh).

Usage: python3 -I fetch_api.py DL_DIR
Every answer is saved under DL_DIR; an existing non-empty file is kept. Network errors are retried with backoff and
then raised. GraphQL answers that contain "errors" stop the script. FinnGen summary statistics are read by remote
tabix (pysam) from the public FinnGen R12 bucket: only the rows needed are saved, and the tabix indexes are cached
in DL_DIR/tbi.
"""
import gzip
import json
import os
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

DL = Path(sys.argv[1]).resolve()
DL.mkdir(parents=True, exist_ok=True)
UA = {"User-Agent": "biomedical-bets-fetch/1.0"}
GNOMAD = "https://gnomad.broadinstitute.org/api"
MANE = "ENST00000295006"                       # CAPN2 MANE Select transcript
VARIANTS = {"fs462": "1-223759329-G-GGAGC",     # c.1379_1382dup, p.Ser462AlafsTer44
            "splice": "1-223764208-G-A",        # c.1690+1G>A
            "fs592": "1-223769858-GCTGGGGCT-G",  # c.1774_1781del, p.Leu592GlufsTer23
            "dup_ex1": "1-223712873-C-CCACGGTAGGAAGCG",  # c.235_237+11dup at the end of exon 1
            "l600p": "1-223769884-T-C"}         # missense p.Leu600Pro
FG_ENDPOINTS = ["I9_CORATHER", "I9_ANGINA", "I9_IHD", "I9_ATHSCLE", "I9_CHD", "I9_MI_STRICT", "I9_HEARTFAIL",
                "I9_STR", "C_STROKE"]
FG_BUCKET = "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release"
REGION = ("1", 223759329 - 1_000_000, 223759329 + 1_000_000)   # +/- 1 Mb around the frameshift (GRCh38)

Q_GENE = """query($s:String!){ gene(gene_symbol:$s, reference_genome:GRCh38){ gene_id symbol chrom start stop
  canonical_transcript_id mane_select_transcript{ ensembl_id ensembl_version refseq_id }
  gnomad_constraint { exp_lof obs_lof oe_lof oe_lof_lower oe_lof_upper pli }
  pext { flags regions { start stop mean tissues { tissue value } } }
  variants(dataset:gnomad_r4){ variant_id pos ref alt rsids consequence hgvsc hgvsp lof lof_filter lof_flags
     transcript_id flags exome { ac an homozygote_count filters } genome { ac an homozygote_count filters } } } }"""
Q_TX = """query($t:String!){ transcript(transcript_id:$t, reference_genome:GRCh38){ transcript_id transcript_version
  chrom start stop strand exons { feature_type start stop } gene { symbol } } }"""
Q_VARIANT = """query($vid:String!){ variant(variantId:$vid, dataset:gnomad_r4){ variant_id pos ref alt rsids flags
  lof_curations { gene_id gene_symbol verdict flags project }
  in_silico_predictors { id value flags }
  transcript_consequences { gene_symbol gene_id transcript_id transcript_version major_consequence hgvsc hgvsp
                            is_canonical is_mane_select lof lof_filter lof_flags }
  exome { ac an homozygote_count filters flags populations { id ac an }
          quality_metrics { allele_balance { alt { bin_edges bin_freq } } } }
  genome { ac an homozygote_count filters flags populations { id ac an } } } }"""


def fetch(url, dest, data=None, headers=None):
    if dest.exists() and dest.stat().st_size > 0:
        print("have", dest)
        return
    h = dict(UA, **(headers or {}))
    last = None
    for k in range(6):
        try:
            req = urllib.request.Request(url, data=data, headers=h)
            with urllib.request.urlopen(req, timeout=300) as r:
                raw = r.read()
            break
        except urllib.error.HTTPError as e:   # a client error (4xx other than 429) is a bad request: fail now
            if 400 <= e.code < 500 and e.code != 429:
                raise RuntimeError(f"{url}: HTTP {e.code} {e.read()[:300]!r}") from e
            last = e
            print(f"retry {k} {url}: {e!r}", flush=True)
            time.sleep(10 * 2 ** k)
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:   # network: retry with backoff
            last = e
            print(f"retry {k} {url}: {e!r}", flush=True)
            time.sleep(10 * 2 ** k)
    else:
        raise RuntimeError(f"failed {url}: {last!r}")
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    d = json.loads(raw)
    if isinstance(d, dict) and d.get("errors"):
        raise RuntimeError(f"API errors for {dest.name}: {json.dumps(d['errors'])[:500]}")
    dest.write_text(json.dumps(d))
    print("got ", dest)


def fetch_file(url, dest):
    """Download a plain file (no JSON check) with the same retry rules as fetch()."""
    if dest.exists() and dest.stat().st_size > 0:
        print("have", dest)
        return
    last = None
    for k in range(6):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=300) as r:
                raw = r.read()
            break
        except urllib.error.HTTPError as e:
            if 400 <= e.code < 500 and e.code != 429:
                raise RuntimeError(f"{url}: HTTP {e.code} {e.read()[:300]!r}") from e
            last = e
            print(f"retry {k} {url}: {e!r}", flush=True)
            time.sleep(10 * 2 ** k)
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
            last = e
            print(f"retry {k} {url}: {e!r}", flush=True)
            time.sleep(10 * 2 ** k)
    else:
        raise RuntimeError(f"failed {url}: {last!r}")
    if not raw:
        raise RuntimeError(f"empty download: {url}")
    dest.write_bytes(raw)
    print("got ", dest)


def graphql(query, variables, dest):
    body = json.dumps({"query": query, "variables": variables}).encode()
    fetch(GNOMAD, dest, data=body, headers={"Content-Type": "application/json"})
    time.sleep(1)


graphql(Q_GENE, {"s": "CAPN2"}, DL / "gnomad_r4_capn2_gene.json")
graphql(Q_TX, {"t": MANE}, DL / "gnomad_mane_transcript.json")
for k, vid in VARIANTS.items():
    graphql(Q_VARIANT, {"vid": vid}, DL / f"gnomad_r4_variant_{k}.json")
fetch("https://main.genebass.org/api/phewas/ENSG00000162909?burdenSet=pLoF", DL / "genebass_capn2_plof.json")
fetch("https://main.genebass.org/api/phewas/ENSG00000130164?burdenSet=pLoF", DL / "genebass_ldlr_plof.json")
for k in ("fs462", "l600p"):
    c, p, r, a = VARIANTS[k].split("-")
    fetch(f"https://r12.finngen.fi/api/variant/{c}:{p}-{r}-{a}", DL / f"finngen_r12_phewas_{k}.json")
c, p, r, a = VARIANTS["fs462"].split("-")
fetch(f"https://api.finngen.fi/api/ld?variant={c}:{p}:{r}:{a}&panel=sisu42&window=1000000&r2_thresh=0.05",
      DL / "finngen_ld_fs462.json")
fetch(f"https://api.finngen.fi/api/ld?variant={c}:{p}:{r}:{a}&panel=sisu42&window=500000&r2_thresh=0",
      DL / "finngen_ld_fs462_all.json")
# FinnGen R12 loss-of-function burden tests: the variants pooled per gene, and the results with -log10 p > 3
FG_LOF = "https://storage.googleapis.com/finngen-public-data-r12/lof/data"
fetch_file(f"{FG_LOF}/finngen_R12_lof_variants.txt", DL / "finngen_R12_lof_variants.txt")
fetch_file(f"{FG_LOF}/finngen_R12_sig.txt", DL / "finngen_R12_lof_sig.txt")

# FinnGen R12 summary statistics by remote tabix: the CAPN2 variants in each endpoint, and the +/- 1 Mb region of the
# coronary atherosclerosis endpoint.
out_v, out_r = DL / "finngen_r12_capn2_variants.tsv", DL / "finngen_r12_I9_CORATHER_region.tsv.gz"
if not (out_v.exists() and out_v.stat().st_size > 0 and out_r.exists() and out_r.stat().st_size > 0):
    import pysam
    tbi = DL / "tbi"
    tbi.mkdir(exist_ok=True)
    os.chdir(tbi)                      # pysam caches remote indexes in the working directory
    want = {(int(v.split("-")[1]), v.split("-")[2], v.split("-")[3]): k for k, v in VARIANTS.items()}
    header = None
    rows = []
    for ep in FG_ENDPOINTS:
        url = f"{FG_BUCKET}/finngen_R12_{ep}.gz"
        for k in range(5):
            try:
                tb = pysam.TabixFile(url, index=url + ".tbi")
                break
            except OSError as e:
                print(f"retry {k} {ep}: {e!r}", flush=True)
                time.sleep(10 * 2 ** k)
        else:
            raise RuntimeError(f"failed to open FinnGen {ep}")
        header = tb.header[-1].lstrip("#").split("\t")
        for line in tb.fetch("1", 223712800, 223769900):
            x = line.split("\t")
            key = (int(x[1]), x[2], x[3])
            if key in want:
                rows.append([ep, want[key]] + x)
        if ep == "I9_CORATHER":
            with gzip.open(out_r, "wt") as f:
                f.write("\t".join(header) + "\n")
                for line in tb.fetch(*REGION):
                    f.write(line + "\n")
        tb.close()
        print("finngen", ep, flush=True)
    with open(out_v, "w") as f:
        f.write("\t".join(["endpoint", "key"] + header) + "\n")
        for r in rows:
            f.write("\t".join(r) + "\n")
else:
    print("have", out_v, out_r)
