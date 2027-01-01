"""Step 2: lead-variant tables, the phosphatidylinositol (PI) share of credible sets by lead frequency, gnomAD
frequencies of the low-frequency Landstra leads, and the variant sets used downstream.

Sets
  rare PI leads  low-frequency (lead MAF < 0.05) Landstra lead variants that lead at least one PI or LPI credible set
  both-cohort    rare PI leads whose implied sample size (1 / (SE^2 * 2f(1-f)) over the trait n, read from the
                 complete-sample summary statistics) is at least 0.95, i.e. variants that entered the meta-analysis
                 from both Rhineland and EPIC-Potsdam
  RONLY23        the remaining rare PI leads, which entered from the Rhineland Study only; split into EXCESS (allele
                 more common in the summary statistics than in gnomAD v4 non-Finnish Europeans) and DEFICIT
  CTRL           rare non-PI Landstra leads whose MAF in the complete-sample summary statistics lies within 0.67-1.5x
                 of gnomAD, pruned to one per 500-kb cluster (strongest p), then for each RONLY23 variant the one
                 nearest in that MAF (without replacement; ties broken by a seeded random key)
  PICTRL         lead variants of other Landstra PI or LPI credible sets, one per 500-kb cluster (strongest p)
"""
import json
import time
import urllib.error
import urllib.request

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

import pyarrow.parquet as pq

from common import WORK, VEP, GNOMAD, OT, studies, read_rows, alt_stats, write_tsv

cs = pd.read_csv(WORK / "ot_lipid_cs.tsv.gz", sep="\t", dtype={"pubmedId": str})
cs = cs[cs.maf.notna()].copy()
cs["pi"] = cs.cls.isin(["PI", "LPI"])
cs["rare"] = cs.maf < 0.05
AUTH = {"42069741": "Landstra", "35668104": "Cadby", "37907536": "Ottensmann", "34503513": "Harshfield"}


def share_row(g, label):
    t = np.array([[(g.rare & g.pi).sum(), (g.rare & ~g.pi).sum()], [(~g.rare & g.pi).sum(), (~g.rare & ~g.pi).sum()]])
    o, p = fisher_exact(t)
    return dict(study=label, n_cs=len(g), n_rare=int(g.rare.sum()), n_common=int((~g.rare).sum()), pi_rare=int(t[0, 0]),
                pi_common=int(t[1, 0]), share_rare=t[0, 0] / g.rare.sum(), share_common=t[1, 0] / (~g.rare).sum(),
                odds_ratio=o, p=p)


# ------------------------------------------------------------------------------------------ Landstra lead table
land = cs[cs.pubmedId == "42069741"]
agg = land.groupby("leadVariantId").agg(n_cs=("id", "size"), n_pi=("pi", "sum"), maf=("maf", "median"),
                                        eaf=("eaf", "median"), best=("log10p", "min"), beta_med=("beta", "median"))
agg["group"] = np.where(agg.n_pi > 0, "PI", "nonPI")
agg = agg.reset_index()
rare = agg[agg.maf < 0.05].copy().sort_values("leadVariantId")
print("Landstra lead variants", len(agg), "low-frequency", len(rare), rare.group.value_counts().to_dict())

# ------------------------------------------------------------------------------- gnomAD v4 via Ensembl VEP REST
ids = rare.leadVariantId.tolist()
recs = []
for i in range(0, len(ids), 150):
    cp = VEP / f"vep_rare_leads_{i}.json"
    chunk = ids[i:i + 150]
    if cp.exists():
        d = json.loads(cp.read_text())
    else:
        body = json.dumps({"variants": [f"{v.split('_')[0]} {v.split('_')[1]} {v} {v.split('_')[2]} {v.split('_')[3]} . . ."
                                        for v in chunk]}).encode()
        req = urllib.request.Request("https://rest.ensembl.org/vep/human/region?canonical=1&af_gnomade=1&af_gnomadg=1&af=1",
                                     data=body, headers={"Content-Type": "application/json", "Accept": "application/json",
                                                         "User-Agent": "generic-research-client/1.0"})
        with urllib.request.urlopen(req, timeout=300) as fh:
            d = json.load(fh)
        cp.write_text(json.dumps(d))
        time.sleep(1)
    recs.extend(d)
ann = []
for d in recs:
    vid = d["id"]
    alt = vid.split("_")[3]
    rs, fr = [], {}
    for cv in d.get("colocated_variants", []) or []:
        if cv.get("id", "").startswith("rs"):
            rs.append(cv["id"])
        f = (cv.get("frequencies") or {}).get(alt)
        if f:
            fr = f
    tc = [t for t in d.get("transcript_consequences", []) or [] if t.get("canonical") == 1]
    ann.append(dict(leadVariantId=vid, rsid=";".join(rs), most_severe=d.get("most_severe_consequence"),
                    canon_genes=";".join(sorted({t.get("gene_symbol", "") for t in tc} - {""})),
                    aa=";".join(sorted({f"{t.get('gene_symbol')}:{t.get('amino_acids', '')}{t.get('protein_start', '')}"
                                        for t in tc if t.get("amino_acids")})),
                    gnomadg_nfe=fr.get("gnomadg_nfe"), gnomade_nfe=fr.get("gnomade_nfe")))
ann = pd.DataFrame(ann)
assert len(ann) == len(rare), (len(ann), len(rare))
rare = rare.merge(ann, on="leadVariantId", how="left")
# gnomAD v4.1 filter status of each lead (browser API, cached): the genome frequency is used unless the genome call
# fails gnomAD's filters, in which case the exome frequency is used
gp = GNOMAD / "rare_lead_filters.json"
gf = json.loads(gp.read_text()) if gp.exists() else {}
q = "query($v:String!){ variant(variantId:$v, dataset:gnomad_r4){ variant_id genome{ filters } exome{ filters } } }"
for v in ids:
    if v in gf:
        continue
    req = urllib.request.Request("https://gnomad.broadinstitute.org/api",
                                 data=json.dumps({"query": q, "variables": {"v": v.replace("_", "-")}}).encode(),
                                 headers={"Content-Type": "application/json", "User-Agent": "generic-research-client/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=120) as fh:
            gf[v] = json.load(fh)
    except urllib.error.HTTPError as e:     # the API answers 400 for a few IDs it cannot parse; recorded as no record
        print(f"warning: gnomAD API {e.code} for {v}; treated as no gnomAD record")
        gf[v] = {"errors": [f"HTTP {e.code}"]}
    time.sleep(0.3)
gp.write_text(json.dumps(gf))


def genome_filtered(v):
    rec = ((gf.get(v) or {}).get("data") or {}).get("variant") or {}
    return bool((rec.get("genome") or {}).get("filters"))


rare["genome_filtered"] = rare.leadVariantId.map(genome_filtered)
rare["gn"] = np.where(rare.gnomadg_nfe.notna() & ~rare.genome_filtered, rare.gnomadg_nfe, rare.gnomade_nfe)
print("leads whose gnomAD genome call fails filters (exome frequency used):",
      rare[rare.genome_filtered & rare.gnomadg_nfe.notna()].leadVariantId.tolist())
CODING = ("missense", "stop_gained", "stop_lost", "start_lost", "splice_donor", "splice_acceptor", "synonymous",
          "frameshift", "inframe")
rare["coding"] = [isinstance(m, str) and any(m.startswith(c) for c in CODING) for m in rare.most_severe]

# --------------------------------------------- allele frequency and implied n from the complete-sample statistics
st = studies()
COMPLETE = ["GCST90829960", "GCST90829987"]          # CE (FA12:0) and Cer (FA16:0), Model 1, n 7,280 each
loc = dict(zip(st.accession, st.sumstats_location))
nmap = dict(zip(st.accession, st.n))
pi_ids = rare[rare.group == "PI"].leadVariantId.tolist()
rows = pd.concat([read_rows(a, loc[a], pi_ids) for a in COMPLETE])
fa = []
for v in pi_ids:
    s = alt_stats(rows, v)
    for a, (b, se, f, pv) in s.items():
        fa.append(dict(leadVariantId=v, acc=a, f=f, n_ratio=1 / (se ** 2 * 2 * f * (1 - f)) / nmap[a]))
fa = pd.DataFrame(fa).groupby("leadVariantId").agg(file_af=("f", "mean"), n_ratio=("n_ratio", "mean"), k=("acc", "size"))
assert (fa.k == 2).all() and len(fa) == len(pi_ids), fa
pi = rare[rare.group == "PI"].merge(fa, left_on="leadVariantId", right_index=True)
pi["cohorts"] = np.where(pi.n_ratio >= 0.95, "both", "Rhineland only")
pi["fold_gnomad"] = pi.file_af / pi.gn
pi["sub"] = np.where(pi.cohorts == "both", "both", np.where(pi.file_af > pi.gn, "EXCESS", "DEFICIT"))
lead_pi = land[land.pi].sort_values(["log10p", "id"]).groupby("leadVariantId").head(1).set_index("leadVariantId")
pi["beta_lead"] = pi.leadVariantId.map(lead_pi.beta)
pi["trait_lead"] = pi.leadVariantId.map(lead_pi.traitFromSource)
ron = pi[pi.cohorts == "Rhineland only"].copy()
print("rare PI leads", len(pi), "Rhineland only", len(ron), ron["sub"].value_counts().to_dict())

# ----------------------------------------------------------------------------------------------------- CTRL
non = rare[(rare.group == "nonPI") & rare.gn.notna()].copy()
nids = non.leadVariantId.tolist()
nrows = pd.concat([read_rows(a, loc[a], nids) for a in COMPLETE])
nf = []
for v in nids:
    for a, (b, se, f, pv) in alt_stats(nrows, v).items():
        nf.append(dict(leadVariantId=v, acc=a, f=f, n_ratio=1 / (se ** 2 * 2 * f * (1 - f)) / nmap[a]))
nf = pd.DataFrame(nf).groupby("leadVariantId").agg(file_af=("f", "mean"), n_ratio=("n_ratio", "mean"), k=("acc", "size"))
non = non.merge(nf[nf.k == 2], left_on="leadVariantId", right_index=True)
non["file_maf"] = np.minimum(non.file_af, 1 - non.file_af)
non["r"] = non.file_maf / np.minimum(non.gn, 1 - non.gn)
wb = non[(non.r >= 0.67) & (non.r <= 1.5)].copy()
wb["c"] = [v.split("_")[0] for v in wb.leadVariantId]
wb["p"] = [int(v.split("_")[1]) for v in wb.leadVariantId]
kept = []
for _, r in wb.sort_values(["best", "leadVariantId"]).iterrows():      # one lead per 500-kb cluster, strongest p
    if any(k.c == r.c and abs(k.p - r.p) < 500_000 for k in kept):
        continue
    kept.append(r)
pool = pd.DataFrame(kept).drop(columns=["c", "p"])
pool["tie"] = np.random.default_rng(2026).random(len(pool))
ron["file_maf"] = np.minimum(ron.file_af, 1 - ron.file_af)
chosen = []
for _, a in ron.sort_values("leadVariantId").iterrows():
    take = pool.assign(d=(pool.file_maf - a.file_maf).abs()).sort_values(["d", "tie"]).head(1)
    chosen.append(take.assign(match_for=a.leadVariantId))
    pool = pool[~pool.leadVariantId.isin(take.leadVariantId)]
ctrl = pd.concat(chosen).drop(columns=["d", "tie"])
assert ctrl.r.between(0.67, 1.5).all() and ctrl.leadVariantId.is_unique
print(f"rare non-PI leads with gnomAD and both complete-sample files {len(non)}, frequency-concordant {len(wb)}, "
      f"after 500-kb pruning {len(kept)}, CTRL {len(ctrl)}; median MAF {ron.file_maf.median():.4f} vs "
      f"{ctrl.file_maf.median():.4f}")

# --------------------------------------------------------------------------------------------------- PICTRL
lcs = land[land.pi & ~land.leadVariantId.isin(ron.leadVariantId)]
best = lcs.sort_values(["log10p", "id"]).groupby("leadVariantId").head(1).copy()
best["c"] = [v.split("_")[0] for v in best.leadVariantId]
best["p"] = [int(v.split("_")[1]) for v in best.leadVariantId]
keep = []
for _, r in best.sort_values(["log10p", "leadVariantId"]).iterrows():
    if any(k.c == r.c and abs(k.p - r.p) < 500_000 for k in keep):
        continue
    keep.append(r)
pictrl = pd.DataFrame(keep)[["leadVariantId", "traitFromSource", "beta", "log10p", "maf", "nSamples"]]
print("PICTRL", len(pictrl))

# ------------------------------------------------------------------------------------------ PI share by study
share = [share_row(cs[cs.pubmedId == pm], AUTH[pm]) for pm in ["42069741", "35668104", "37907536", "34503513"]]
share.append(share_row(land[~land.leadVariantId.isin(ron.leadVariantId)], "Landstra without RONLY23"))
# Harshfield 2021 pools two cohorts in Open Targets: PROMIS (South Asian) and INTERVAL (British)
sto = pq.read_table(OT / "study", columns=["studyId", "cohorts"]).to_pandas()
coh = dict(zip(sto.studyId, [",".join(c) if c is not None else "" for c in sto.cohorts]))
har = cs[cs.pubmedId == "34503513"]
for c in ("PROMIS", "INTERVAL"):
    share.append(share_row(har[har.studyId.map(coh) == c], f"Harshfield {c}"))
assert sum(r["n_cs"] for r in share[-2:]) == len(har)
share = pd.DataFrame(share)
print(share.to_string(index=False))
ron_cs = land[land.leadVariantId.isin(ron.leadVariantId)]
extra = dict(rare_pi_cs_led_by_ronly=int((ron_cs.pi & ron_cs.rare).sum()), nonpi_cs_led_by_ronly=int((~ron_cs.pi).sum()),
             rare_pi_cs=int((land.pi & land.rare).sum()))
print(extra)

write_tsv(share, "pi_share_by_study.tsv")
write_tsv(pd.DataFrame([extra]), "ronly_cs_counts.tsv")
write_tsv(rare.sort_values("leadVariantId"), "rare_leads.tsv")
write_tsv(pi.sort_values(["sub", "leadVariantId"]), "rare_pi_leads.tsv")
write_tsv(ctrl.sort_values(["match_for", "leadVariantId"]), "ctrl.tsv")
write_tsv(pictrl.sort_values("leadVariantId"), "pictrl.tsv")
