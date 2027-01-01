"""Fetch step (called by fetch_data.sh): linkage disequilibrium of the top eQTL variants at chromosome 14.

For ERO1A and TXNDC16 in every GTEx tissue whose eQTL Catalogue extract has a nominal eQTL for the gene (minimum
p < 1e-6), and for ERO1A in whole blood regardless, the variant with the smallest eQTL p within +-250 kb of
rs117463339 is taken, and its pairwise r2 with rs117463339 and with rs74520652 in 1000 Genomes phase 3 Europeans is
requested from the Ensembl REST pairwise LD endpoint. Writes DL/ensembl/ld_eqtl_leads.tsv (existing results kept).
A lead without an rsid stops the step. Ensembl reports LD only for pairs with r2 >= 0.05, so an empty answer is
recorded as NaN and read as r2 < 0.05. Further records: the LD partners of rs117463339 and their consequences, gene
symbols, the strongest common variant near the lead and its LD with the lead and with each eQTL lead.
"""
import json
import time
import urllib.request

import pandas as pd

from common import BLOOD, DL, LEAD14, PROXY14, VARIANTS, WINDOW_COLOC, load_eqtl

GENES = {"ENSG00000197930": "ERO1A", "ENSG00000087301": "TXNDC16"}
OUT = DL / "ensembl" / "ld_eqtl_leads.tsv"
E = "https://rest.ensembl.org/ld/human/pairwise/{a}/{b}?population_name=1000GENOMES:phase_3:EUR;content-type=application/json"


def pairwise(a, b):
    for k in range(8):
        try:
            with urllib.request.urlopen(E.format(a=a, b=b), timeout=120) as r:
                d = json.load(r)
            time.sleep(0.2)
            return float(d[0]["r2"]) if d else float("nan")   # empty answer: no LD record (r2 not computable)
        except Exception as e:  # network errors are retried, then raised
            print(f"retry {k + 1} {a} {b}: {e}")
            time.sleep(10 * (k + 1))
    raise SystemExit(f"Ensembl pairwise LD failed for {a} {b}")


paths = pd.read_csv(DL / "eqtlcat" / "tabix_ftp_paths.tsv", sep="\t", dtype=str)
paths = paths[(paths.study_label == "GTEx") & (paths.quant_method == "ge")].sort_values("dataset_id")
lo, hi = VARIANTS[LEAD14]["pos"] - WINDOW_COLOC, VARIANTS[LEAD14]["pos"] + WINDOW_COLOC
leads = []
for q, tissue in zip(paths.dataset_id, paths.sample_group):
    e = load_eqtl(q, "14")
    e = e[(e.position >= lo) & (e.position <= hi) & e.gene_id.isin(GENES)].dropna(subset=["pvalue"])
    for gid, g in e.groupby("gene_id"):
        top = g.sort_values(["pvalue", "position"]).iloc[0]
        if top.pvalue < 1e-6 or (q == BLOOD and GENES[gid] == "ERO1A"):
            if not isinstance(top.rsid, str) or not top.rsid.startswith("rs"):
                raise SystemExit(f"top eQTL variant without rsid: {q} {gid} {top.variant}")
            leads.append({"dataset": q, "tissue": tissue, "gene": GENES[gid], "variant": top.variant, "rsid": top.rsid,
                          "eqtl_p": top.pvalue, "eqtl_beta_alt": top.beta})
leads = pd.DataFrame(leads)
have = pd.read_csv(OUT, sep="\t") if OUT.exists() else pd.DataFrame(columns=["rsid", "r2_lead", "r2_proxy"])
cache = {r.rsid: (r.r2_lead, r.r2_proxy) for r in have.itertuples()}
rows = []
for rs in sorted(set(leads.rsid)):
    if rs not in cache:
        cache[rs] = (1.0 if rs == LEAD14 else pairwise(LEAD14, rs), 1.0 if rs == PROXY14 else pairwise(PROXY14, rs))
        print(f"LD {rs}: r2 with {LEAD14} {cache[rs][0]}, with {PROXY14} {cache[rs][1]}")
    rows.append({"rsid": rs, "r2_lead": cache[rs][0], "r2_proxy": cache[rs][1]})
pd.DataFrame(rows).sort_values("rsid").to_csv(OUT, sep="\t", index=False)
leads.sort_values(["gene", "dataset"]).to_csv(DL / "ensembl" / "eqtl_leads_chr14.tsv", sep="\t", index=False)
print(f"{len(leads)} tissue-gene leads, {len(rows)} distinct variants -> {OUT}")

# Gene symbols for every gene id in the extracts (Ensembl REST lookup, POST)
GL = DL / "ensembl" / "gene_lookup.json"
if not GL.exists():
    ids = set()
    for q in paths.dataset_id:
        for c in ("14", "22"):
            ids |= set(load_eqtl(q, c).gene_id.dropna())
    body = json.dumps({"ids": sorted(ids)}).encode()
    for k in range(8):
        try:
            req = urllib.request.Request("https://rest.ensembl.org/lookup/id", data=body, method="POST",
                                         headers={"Content-Type": "application/json", "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=300) as r:
                d = json.load(r)
            break
        except Exception as e:
            print(f"retry {k + 1} gene lookup: {e}")
            time.sleep(10 * (k + 1))
    else:
        raise SystemExit("Ensembl gene lookup failed")
    missing = [i for i in ids if not d.get(i)]
    if missing:
        print(f"WARNING: {len(missing)} gene ids without an Ensembl record (retired ids): {sorted(missing)[:10]}")
    with open(GL.with_suffix(".part"), "w") as f:
        json.dump({i: ({"symbol": d[i].get("display_name"), "start": d[i]["start"], "end": d[i]["end"],
                        "strand": d[i]["strand"], "biotype": d[i].get("biotype")} if d.get(i) else None)
                   for i in sorted(ids)}, f, indent=0, sort_keys=True)
    GL.with_suffix(".part").rename(GL)
    print(f"gene lookup: {len(ids)} ids -> {GL}")

# Variants in LD with rs117463339 (1000 Genomes phase 3 EUR, r2 >= 0.5, 500 kb window) and their consequences (VEP),
# to ask whether any other protein-altering variant travels with the lead.
LW = DL / "ensembl" / "ld_window_rs117463339.json"
if not LW.exists():
    url = ("https://rest.ensembl.org/ld/human/rs117463339/1000GENOMES:phase_3:EUR"
           "?r2=0.5;window_size=500;content-type=application/json")
    for k in range(8):
        try:
            with urllib.request.urlopen(url, timeout=300) as r:
                d = json.load(r)
            break
        except Exception as e:
            print(f"retry {k + 1} LD window: {e}")
            time.sleep(10 * (k + 1))
    else:
        raise SystemExit("Ensembl LD window failed")
    with open(LW.with_suffix(".part"), "w") as f:
        json.dump(d, f, indent=0, sort_keys=True)
    LW.with_suffix(".part").rename(LW)
    print(f"LD window: {len(d)} partners -> {LW}")
VW = DL / "ensembl" / "vep_ld_partners.json"
if not VW.exists():
    ids = sorted({LEAD14} | {r["variation2"] for r in json.load(open(LW))})
    body = json.dumps({"ids": ids, "mane": 1, "canonical": 1}).encode()
    for k in range(8):
        try:
            req = urllib.request.Request("https://rest.ensembl.org/vep/human/id", data=body, method="POST",
                                         headers={"Content-Type": "application/json", "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=300) as r:
                d = json.load(r)
            break
        except Exception as e:
            print(f"retry {k + 1} VEP partners: {e}")
            time.sleep(10 * (k + 1))
    else:
        raise SystemExit("Ensembl VEP for LD partners failed")
    with open(VW.with_suffix(".part"), "w") as f:
        json.dump(d, f, indent=0, sort_keys=True)
    VW.with_suffix(".part").rename(VW)
    print(f"VEP: {len(ids)} variants -> {VW}")

# The strongest common variant (CLSA effect allele frequency 0.05-0.95) within +-250 kb of the lead: its LD with the lead.
CV = DL / "ensembl" / "ld_lead_common.tsv"
if not CV.exists():
    from common import load_gwas
    g = load_gwas("clsa", "14")
    g = g[(g.pos >= lo) & (g.pos <= hi) & g.eaf.between(0.05, 0.95)].sort_values(["logp", "pos"], ascending=[False, True])
    top = g.iloc[0]
    if not str(top.rsid).startswith("rs"):
        raise SystemExit(f"top common variant without rsid at {top.pos}")
    url = E.format(a=LEAD14, b=top.rsid)
    with urllib.request.urlopen(url, timeout=120) as r:
        d = json.load(r)
    pd.DataFrame([{"rsid": top.rsid, "pos": int(top.pos), "r2_lead": float(d[0]["r2"]),
                   "dprime_lead": float(d[0]["d_prime"])}]).to_csv(CV, sep="\t", index=False)
    print(f"common variant {top.rsid}: r2 with lead {d[0]['r2']}")

# LD of each eQTL lead with that common variant
LC = DL / "ensembl" / "ld_eqtl_leads_common.tsv"
cvr = pd.read_csv(CV, sep="\t").iloc[0].rsid
have = pd.read_csv(LC, sep="\t") if LC.exists() else pd.DataFrame(columns=["rsid", "r2_common"])
cache = dict(zip(have.rsid, have.r2_common))
for rs in sorted(set(leads.rsid)):
    if rs not in cache:
        cache[rs] = 1.0 if rs == cvr else pairwise(cvr, rs)
pd.DataFrame(sorted(cache.items()), columns=["rsid", "r2_common"]).to_csv(LC, sep="\t", index=False)
print(f"LD with {cvr}: {len(cache)} eQTL leads -> {LC}")
