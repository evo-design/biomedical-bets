"""Pull the web-API inputs of fgl1-preeclampsia into DL (cached: existing files are kept).

    python3 -I analysis/fgl1-preeclampsia/00_fetch_api.py <DL>

  - FinnGen PheWeb R12 (r12.finngen.fi): phenome-wide results for the FGL1 frameshift rs201941547 (8-17868961-A-AT)
    and the FGL1 missense rs2653414 (p.Trp256Leu, 8-17868560-C-A), GRCh38.
  - gnomAD v4.1 GraphQL API: exome and genome allele counts by genetic ancestry group for the same two variants.
  - Ensembl REST: linkage disequilibrium in the 1000 Genomes phase 3 Finnish sample (FIN) around the frameshift
    (500 kb window, pairs with r2 >= 0.05, Ensembl's default) and for three named pairs.
  - Genebass (UK Biobank, 394,841 exomes): FGL1 (ENSG00000104760) phenome-wide gene-burden results for predicted
    loss-of-function (pLoF), missense and low-confidence pLoF, and synonymous variants, and the phenotype list.
  - BioBank Japan PheWeb (pheweb.jp): results for the two variants at their GRCh37 positions (8:17726470 A>AT and
    8:17726069 C>A).
  - UniProt Q08830 (FGL1 protein features) and Ensembl protein-coding genes within 500 kb of the frameshift (for the
    figure).
Each call is retried with back-off; a call that still fails stops the pipeline.
"""
import gzip
import json
import sys
import time
import urllib.request
from pathlib import Path

DL = Path(sys.argv[1])
UA = {"User-Agent": "Mozilla/5.0 (biomedical-bets analysis)"}
FS38, MS38 = "8-17868961-A-AT", "8-17868560-C-A"
FS37, MS37 = "8-17726470-A-AT", "8-17726069-C-A"
FIN = "1000GENOMES:phase_3:FIN"


def fetch(url, dest, data=None, tries=8):
    dest = DL / dest
    if dest.exists() and dest.stat().st_size > 0:
        print("have", dest)
        return json.loads(dest.read_text())
    dest.parent.mkdir(parents=True, exist_ok=True)
    last = None
    for a in range(tries):
        try:
            req = urllib.request.Request(url, headers={**UA, "Content-Type": "application/json", "Accept-Encoding": "gzip"},
                                         data=None if data is None else json.dumps(data).encode())
            with urllib.request.urlopen(req, timeout=300) as r:
                raw = r.read()
            while raw[:2] == b"\x1f\x8b":     # some servers compress twice
                raw = gzip.decompress(raw)
            obj = json.loads(raw)
            if isinstance(obj, dict) and obj.get("errors"):
                raise RuntimeError(f"API errors: {obj['errors']}")
            dest.write_bytes(raw)
            print("got ", url, "->", dest)
            return obj
        except Exception as e:  # noqa: BLE001 - logged and retried, then re-raised
            last = e
            print(f"WARNING attempt {a + 1}/{tries} failed for {url}: {e}", file=sys.stderr, flush=True)
            time.sleep(min(120, 10 * (a + 1)))
    raise RuntimeError(f"giving up on {url}: {last}")


# FinnGen PheWeb R12
for v in (FS38, MS38):
    fetch(f"https://r12.finngen.fi/api/variant/{v}", f"finngen_pheweb/variant_{v}.json")

# gnomAD v4.1
Q = """query($v: String!) { variant(variantId: $v, dataset: gnomad_r4) { variant_id rsids
  exome { ac an homozygote_count populations { id ac an homozygote_count } }
  genome { ac an homozygote_count populations { id ac an homozygote_count } }
  transcript_consequences { gene_symbol transcript_id is_canonical major_consequence hgvsc hgvsp lof } } }"""
for v in (FS38, MS38):
    fetch("https://gnomad.broadinstitute.org/api", f"gnomad/{v}.json", data={"query": Q, "variables": {"v": v}})

# Ensembl LD (1000 Genomes phase 3, Finnish)
E = "https://rest.ensembl.org/ld/human"
fetch(f"{E}/rs201941547/{FIN}?window_size=500;content-type=application/json", "ensembl_ld/window_rs201941547_FIN.json")
fetch(f"{E}/rs2653414/{FIN}?window_size=500;content-type=application/json", "ensembl_ld/window_rs2653414_FIN.json")
for b in ("rs2653414", "rs80085789"):
    fetch(f"{E}/pairwise/rs201941547/{b}?population_name={FIN};content-type=application/json",
          f"ensembl_ld/pair_rs201941547_{b}_FIN.json")

# Genebass
G = "https://main.genebass.org/api"
fetch(f"{G}/phenotypes", "genebass/phenotypes.json")
for bs, tag in (("pLoF", "pLoF"), ("missense%7CLC", "missense_LC"), ("synonymous", "synonymous")):
    fetch(f"{G}/phewas/ENSG00000104760?burdenSet={bs}", f"genebass/fgl1_phewas_{tag}.json")

# BioBank Japan PheWeb (GRCh37)
for v in (FS37, MS37):
    fetch(f"https://pheweb.jp/api/variant/{v}", f"bbj_pheweb/variant_{v}.json")
# UniProt FGL1 and Ensembl genes in the plotted region
fetch("https://rest.uniprot.org/uniprotkb/Q08830.json", "uniprot/Q08830.json")
fetch("https://rest.ensembl.org/overlap/region/human/8:17368961-18368961?feature=gene;biotype=protein_coding;"
      "content-type=application/json", "ensembl/genes_chr8_17.37-18.37Mb.json")
print("00_fetch_api.py done")
