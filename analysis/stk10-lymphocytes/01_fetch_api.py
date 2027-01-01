"""Public API queries that depend on files fetched by fetch_data.sh (called at its end).

Writes, under DATA/stk10-lymphocytes/dl/ (existing non-empty files are kept):
  impc/experiment_Stk10_hematology_mutants.json   per-animal haematology of Stk10 knockout mice (IMPC experiment core)
  impc/experiment_controls_<parameter>.json        per-animal values of the matched controls (same centre, same
                                                   metadata group) for lymphocyte, neutrophil and white cell counts
  vep/ref_<chrom>_<start>_<end>.txt                GRCh38 reference sequence used to orient alleles (Ensembl REST)
  vep/gh_STK10.json, vep/gh_PCSK9.json             Ensembl VEP (canonical transcript, LOFTEE) of Genes & Health variants
  vep/gh_STK10_pair_haplotype.json                 VEP of the two STK10 records carried together, as one haplotype
  vep/bbj_STK10_grch37.json                        VEP (GRCh37 server) of BioBank Japan variants in the STK10 window
  vep/finngen_frameshift.json                      VEP of the FinnGen frameshift 5:172093772 AG>A
  vep/finngen_ld_partners.json                     VEP of the variants in linkage with it (r2 >= 0.5, SISu v4.2)
  chembl/act_<document>.json, chembl/molecules.json  ChEMBL STK10 (CHEMBL3981) activities from Davis et al. 2011
                                                   (CHEMBL1908390) and Klaeger et al. 2017 (CHEMBL3991601), and the
                                                   molecules' names and maximum development phase
Network failures raise after a few retries.
"""
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "stk10-lymphocytes" / "dl"
UA = "biomedical-bets/1.0 (reproducible analysis script)"


def http(url, data=None, accept="application/json", tries=6):
    for a in range(tries):
        try:
            h = {"User-Agent": UA, "Accept": accept}
            if data is not None:
                h["Content-Type"] = "application/json"
            with urllib.request.urlopen(urllib.request.Request(url, data=data, headers=h), timeout=600) as r:
                raw = r.read()
            return raw
        except Exception as e:  # retry, then re-raise
            print(f"WARN {url[:120]} attempt {a + 1}: {e}", flush=True)
            if a == tries - 1:
                raise
            time.sleep(10 * (a + 1))


def cached_json(path, fn):
    path = Path(path)
    if path.exists() and path.stat().st_size > 0:
        print(f"have {path}", flush=True)
        return json.load(open(path))
    obj = fn()
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".part")
    with open(tmp, "w") as f:
        json.dump(obj, f, sort_keys=True)
    tmp.rename(path)
    print(f"wrote {path}", flush=True)
    return obj


# ------------------------------------------------------------------ IMPC per-animal haematology
SOLR = "https://www.ebi.ac.uk/mi/impc/solr/experiment/select"
FL = ("biological_sample_group,sex,zygosity,data_point,parameter_stable_id,parameter_name,procedure_stable_id,"
      "phenotyping_center,metadata_group,strain_accession_id,date_of_experiment,external_sample_id,gene_symbol,colony_id")


def solr(q):
    url = SOLR + "?" + urllib.parse.urlencode(dict(q=q, rows=50000, wt="json", fl=FL))
    js = json.loads(http(url))
    if js["response"]["numFound"] != len(js["response"]["docs"]):
        raise SystemExit(f"IMPC query truncated: {q}")
    return js["response"]["docs"]


mut = cached_json(DL / "impc" / "experiment_Stk10_hematology_mutants.json",
                  lambda: solr('gene_symbol:Stk10 AND procedure_stable_id:IMPC_HEM_002 AND phenotyping_center:"CCP-IMG"'))
if not mut:
    raise SystemExit("no IMPC mutant haematology records for Stk10")
groups = sorted({d["metadata_group"] for d in mut})
for pid in ["IMPC_HEM_032_001", "IMPC_HEM_030_001", "IMPC_HEM_001_001"]:
    q = ('biological_sample_group:control AND phenotyping_center:"CCP-IMG" AND parameter_stable_id:%s AND metadata_group:(%s)'
         % (pid, " OR ".join(groups)))
    docs = cached_json(DL / "impc" / f"experiment_controls_{pid}.json", lambda q=q: solr(q))
    if not docs:
        raise SystemExit(f"no IMPC control records for {pid}")

# ------------------------------------------------------------------ Ensembl reference sequence and VEP
REST = "https://rest.ensembl.org"


def refseq(chrom, start, end):
    p = DL / "vep" / f"ref_{chrom}_{start}_{end}.txt"
    if p.exists() and p.stat().st_size > 0:
        return p.read_text().strip().upper()
    s = http(f"{REST}/sequence/region/human/{chrom}:{start}..{end}:1?coord_system_version=GRCh38", accept="text/plain")
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(s.decode().strip().upper() + "\n")
    return p.read_text().strip().upper()


def orient(df, seq, start):
    """Return (pos, ref, alt) for each row of a GWAS Catalog harmonised table, ref checked against GRCh38."""
    out = []
    for r in df.itertuples():
        p, ea, oa = int(r.base_pair_location), str(r.effect_allele), str(r.other_allele)
        i = p - start
        if seq[i:i + len(oa)] == oa:
            out.append((p, oa, ea))
        elif seq[i:i + len(ea)] == ea:
            out.append((p, ea, oa))
        else:
            raise SystemExit(f"allele mismatch with reference at {p}: {ea}/{oa}")
    return out


def vep(server, chrom, variants):
    res = []
    strs = [f"{chrom} {p} . {r} {a} . . ." for p, r, a in variants]
    for i in range(0, len(strs), 200):
        raw = http(f"{server}/vep/homo_sapiens/region?canonical=1&LoF=1",
                   data=json.dumps({"variants": strs[i:i + 200]}).encode())
        res += json.loads(raw)
        time.sleep(1)
    if len(res) != len(strs):
        print(f"WARNING: VEP returned {len(res)} records for {len(strs)} variants", flush=True)
    return res


def gh_variants(fn, chrom, start, end):
    df = pd.read_csv(DL / "gh" / fn, sep="\t", dtype=str)
    seq = refseq(chrom, start, end + 200)
    return sorted(set(orient(df, seq, start)))


STK = ("5", 172042079, 172188411)
PCS = ("1", 55039445, 55064852)
v_stk = gh_variants("GCST90727334_STK10.tsv", *STK)
cached_json(DL / "vep" / "gh_STK10.json", lambda: vep(REST, "5", v_stk))
v_pcs = gh_variants("GCST90727331_PCSK9.tsv", *PCS)
cached_json(DL / "vep" / "gh_PCSK9.json", lambda: vep(REST, "1", v_pcs))


def pair_haplotype():
    """The two Genes & Health records 5:172093887 TC>T and 5:172093891 C>CT, applied together to one haplotype."""
    s, e = 172093887, 172093892
    seq = refseq("5", s, e)
    if seq[0:2] != "TC" or seq[4] != "C":
        raise SystemExit(f"unexpected reference {seq} at 5:{s}-{e}")
    hap = seq[0] + seq[2:4] + seq[4] + "T" + seq[5:]   # delete the C at 172093888; insert T after 172093891
    return dict(ref=seq, alt=hap, vep=vep(REST, "5", [(s, seq, hap)]))


cached_json(DL / "vep" / "gh_STK10_pair_haplotype.json", pair_haplotype)
cached_json(DL / "vep" / "finngen_frameshift.json", lambda: vep(REST, "5", [(172093772, "AG", "A")]))
# Variants in linkage with the frameshift (FinnGen LD server, SISu v4.2, r2 >= 0.5), annotated to describe them.
ld_partners = sorted({tuple(x["variation2"].split(":")[1:]) for x in
                      json.load(open(DL / "finngen" / "ld_172093772_sisu42_w200k_r2ge0.5.json"))["ld"]})
cached_json(DL / "vep" / "finngen_ld_partners.json",
            lambda: vep(REST, "5", [(int(pos), ref, alt) for pos, ref, alt in ld_partners]))

bbj = json.load(open(DL / "bbj" / "Lym_STK10_region.json"))["data"]
v_bbj = sorted({(int(p), r, a) for p, r, a in zip(bbj["position"], bbj["ref"], bbj["alt"])})
cached_json(DL / "vep" / "bbj_STK10_grch37.json", lambda: vep("https://grch37.rest.ensembl.org", "5", v_bbj))

# ------------------------------------------------------------------ ChEMBL
CH = "https://www.ebi.ac.uk/chembl/api/data"


def chembl_pages(url):
    out = []
    while url:
        js = json.loads(http(url))
        key = [k for k in js if k != "page_meta"][0]
        out += js[key]
        nxt = js["page_meta"]["next"]
        url = f"https://www.ebi.ac.uk{nxt}" if nxt else None
    return out


mols = set()
for doc in ["CHEMBL1908390", "CHEMBL3991601"]:
    acts = cached_json(DL / "chembl" / f"act_{doc}.json",
                       lambda doc=doc: chembl_pages(f"{CH}/activity.json?target_chembl_id=CHEMBL3981&document_chembl_id={doc}&limit=1000"))
    if not acts:
        raise SystemExit(f"no ChEMBL STK10 activities in {doc}")
    mols |= {a["molecule_chembl_id"] for a in acts}


def molecules():
    ids, out = sorted(mols), []
    for i in range(0, len(ids), 50):
        out += chembl_pages(f"{CH}/molecule.json?molecule_chembl_id__in={','.join(ids[i:i + 50])}&limit=50"
                            "&only=molecule_chembl_id,pref_name,max_phase")
    return out


cached_json(DL / "chembl" / "molecules.json", molecules)
print("01_fetch_api.py done", flush=True)
