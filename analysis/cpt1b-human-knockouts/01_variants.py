"""Step 1: CPT1B loss-of-function variants in gnomAD v4.1 and the two that carry homozygotes.

Reads the gnomAD gene, transcript, and variant answers and writes
  results/hc_plof_variants.tsv   every high-confidence (LOFTEE HC) pLoF variant of CPT1B, with allele and homozygote
                                 counts and its position on the MANE Select coding sequence
  results/homozygote_vetting.tsv the checks applied to each variant with a homozygote:
     HC on the MANE Select transcript, no LOFTEE filter or flag, no filter in the dataset that holds the homozygote,
     not in the last coding exon or the last 50 coding bases of the penultimate exon (nonsense-mediated decay rule),
     length of the exon whose splice donor is hit (a skipped exon whose length is not a multiple of 3 shifts the frame),
     SpliceAI, Pangolin, and CADD scores, heterozygote allele balance, and gnomAD v2.1 manual curation
  results/pext_tissues.tsv       pext by GTEx tissue for the regions that hold the two variants (exons 7 and 8; checked
                                 to have identical values in every tissue)
  results/gene_summary.tsv       constraint and counts for the gene
  results/exon_lengths.json      MANE Select coding exon lengths, 5' to 3'
Only totals are written (no ancestry breakdown of homozygote carriers).
"""
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import MANE, RES, VARIANTS, load, write_tsv  # noqa: E402

g = load("gnomad_r4_cpt1b_gene.json")["data"]["gene"]
if g["mane_select_transcript"]["ensembl_id"] != MANE:
    raise SystemExit(f"unexpected MANE transcript {g['mane_select_transcript']}")
tx = load("gnomad_mane_transcript.json")["data"]["transcript"]
strand = tx["strand"]
cds = sorted([e for e in tx["exons"] if e["feature_type"] == "CDS"], key=lambda e: e["start"], reverse=(strand == "-"))
ncds = len(cds)
cds_len = sum(e["stop"] - e["start"] + 1 for e in cds)
last_junction = sum(e["stop"] - e["start"] + 1 for e in cds[:-1])   # coding position of the last exon junction
RES.mkdir(parents=True, exist_ok=True)
with open(RES / "exon_lengths.json", "w") as f:                    # coding exon lengths, 5' to 3' (for the figure)
    json.dump([e["stop"] - e["start"] + 1 for e in cds], f)


def cds_index(pos, pad=0):
    """1-based coding exon holding pos (pad lets splice-site positions just outside an exon count for it)."""
    for i, e in enumerate(cds, 1):
        if e["start"] - pad <= pos <= e["stop"] + pad:
            return i
    return None


def cds_pos(pos):
    acc = 0
    for e in cds:
        if e["start"] <= pos <= e["stop"]:
            return acc + ((pos - e["start"]) if strand == "+" else (e["stop"] - pos)) + 1
        acc += e["stop"] - e["start"] + 1
    return None


def coding_pos(pos, hgvsc):
    """Coding position of pos on the MANE CDS; a splice-site position maps to the nearest exon edge (within 10 bp);
    otherwise (a long deletion that starts deeper in an intron) the first coding number in the HGVS c. name."""
    p = cds_pos(pos)
    if p is not None:
        return p
    acc = 0
    for e in cds:
        n = e["stop"] - e["start"] + 1
        first, last = (e["start"], e["stop"]) if strand == "+" else (e["stop"], e["start"])
        if abs(pos - first) <= 10:
            return acc + 1
        if abs(pos - last) <= 10:
            return acc + n
        acc += n
    m = re.match(r"c\.(\d+)", hgvsc or "")
    return int(m.group(1)) if m else None


def passes_qc(v):
    """At least one of the exome and genome call sets has the variant with AC > 0 and no filter."""
    return any((v.get(k) or {}).get("ac", 0) > 0 and not (v.get(k) or {}).get("filters") for k in ("exome", "genome")
               if v.get(k))


def hom(v):
    return sum(((v.get(k) or {}).get("homozygote_count") or 0) for k in ("exome", "genome"))


def ac(v):
    return sum(((v.get(k) or {}).get("ac") or 0) for k in ("exome", "genome"))


rows = []
for v in g["variants"]:
    if v["lof"] != "HC":
        continue
    rows.append(dict(variant_id=v["variant_id"], pos=v["pos"], consequence=v["consequence"], hgvsc=v["hgvsc"],
                     hgvsp=v["hgvsp"] or "", transcript=v["transcript_id"], lof_flags=v["lof_flags"] or "",
                     exome_ac=(v["exome"] or {}).get("ac") or 0, genome_ac=(v["genome"] or {}).get("ac") or 0,
                     ac=ac(v), hom=hom(v), cds_exon=cds_index(v["pos"], pad=10),
                     coding_pos=coding_pos(v["pos"], v["hgvsc"]), passes_qc=passes_qc(v)))
P = pd.DataFrame(rows).sort_values("pos").reset_index(drop=True)
if P.coding_pos.isna().any():
    raise SystemExit(f"no coding position for {list(P[P.coding_pos.isna()].variant_id)}")
write_tsv(P, "hc_plof_variants.tsv")
if sorted(P[P.hom > 0].variant_id) != sorted(VARIANTS.values()):
    raise SystemExit(f"variants with homozygotes differ from the expected pair: {list(P[P.hom > 0].variant_id)}")

vet = []
for key, vid in VARIANTS.items():
    v = load(f"gnomad_r4_variant_{key}.json")["data"]["variant"]
    v2 = load(f"gnomad_r2_variant_{key}.json")["data"]["variant"]
    m = [t for t in v["transcript_consequences"] if t["transcript_id"] == MANE]
    if len(m) != 1:
        raise SystemExit(f"{vid}: no MANE consequence")
    m = m[0]
    pos = v["pos"]
    ex, ge = v["exome"] or {}, v["genome"] or {}
    i = cds_index(pos, pad=2)
    cp = cds_pos(pos)
    if m["major_consequence"] == "splice_donor_variant":
        e = cds[i - 1]
        exon_len = e["stop"] - e["start"] + 1
        dist = last_junction - sum(x["stop"] - x["start"] + 1 for x in cds[:i])
    else:
        exon_len = None
        dist = last_junction - cp
    nmd_escape = (i == ncds) or (dist <= 50)
    held = [k for k, d in (("exome", ex), ("genome", ge)) if (d.get("homozygote_count") or 0) > 0]
    filt = ";".join(f"{k}:{','.join((ex if k == 'exome' else ge).get('filters') or [])}" for k in held
                    if (ex if k == "exome" else ge).get("filters"))
    ab = ex["quality_metrics"]["allele_balance"]["alt"]
    edges, freq = ab["bin_edges"], ab["bin_freq"]
    nhet_ab = sum(freq)
    mid = sum(f for lo, f in zip(edges[:-1], freq) if 0.35 <= lo < 0.65)
    pred = {p["id"]: float(p["value"]) for p in v["in_silico_predictors"]}
    cur = v2.get("lof_curations") or []
    other_hc = [t for t in v["transcript_consequences"] if t["gene_symbol"] == "CPT1B" and t["hgvsc"]
                and t["lof"] != "HC" and t.get("major_consequence") in ("stop_gained", "splice_donor_variant")]
    vet.append(dict(key=key, variant_id=vid, rsid=",".join(v["rsids"]), consequence=m["major_consequence"],
                    hgvsc=m["hgvsc"].split(":")[-1], hgvsp=(m["hgvsp"] or "").split(":")[-1], lof=m["lof"],
                    lof_filter=m["lof_filter"] or "", lof_flags=m["lof_flags"] or "", cds_exon=i, n_cds_exons=ncds,
                    cds_length=cds_len, cds_pos=cp, donor_exon_length=exon_len,
                    donor_exon_frameshift=(exon_len % 3 != 0) if exon_len else None,
                    nt_to_last_junction=dist, nmd_escape=nmd_escape, hom_dataset=",".join(held),
                    hom_dataset_filters=filt, hom=hom(v), exome_ac=ex.get("ac"), exome_an=ex.get("an"),
                    genome_ac=ge.get("ac") or 0, genome_an=ge.get("an") or 0,
                    het_ab_n=nhet_ab, het_ab_035_065=mid, spliceai=pred.get("spliceai_ds_max"),
                    pangolin=pred.get("pangolin_largest_ds"), cadd=pred.get("cadd"),
                    v2_variant=v2["variant_id"], v2_exome_hom=(v2["exome"] or {}).get("homozygote_count"),
                    v2_curation=";".join(f"{c['verdict']}({c['project']})" for c in cur if c["gene_symbol"] == "CPT1B"),
                    n_cpt1b_tx_not_hc=len(other_hc)))
Vt = pd.DataFrame(vet)
Vt["passes"] = ((Vt.lof == "HC") & (Vt.lof_filter == "") & (Vt.lof_flags == "") & (Vt.hom_dataset_filters == "")
                & ~Vt.nmd_escape)
print(Vt.T.to_string(), flush=True)
write_tsv(Vt, "homozygote_vetting.tsv")

regs = g["pext"]["regions"]
hit = [r for r in regs if any(r["start"] - 10 <= int(v.split("-")[1]) <= r["stop"] + 10 for v in VARIANTS.values())]
means = sorted({r["mean"] for r in hit})
if len(means) != 1:
    raise SystemExit(f"the two variants fall in pext regions with different means: {means}")
if len({tuple(sorted((t["tissue"], t["value"]) for t in r["tissues"])) for r in hit}) != 1:
    raise SystemExit("the pext regions holding the two variants differ in their tissue values")
print(f"pext regions holding the two variants: {[(r['start'], r['stop']) for r in hit]}", flush=True)
T = pd.DataFrame([dict(tissue=t["tissue"], pext=t["value"]) for t in hit[0]["tissues"]])
T = T.sort_values(["pext", "tissue"], ascending=[False, True]).reset_index(drop=True)
T["region_mean"] = means[0]
T["gene_max_region_mean"] = max(r["mean"] for r in regs)
write_tsv(T, "pext_tissues.tsv")

c = g["gnomad_constraint"]
S = pd.DataFrame([dict(gene_id=g["gene_id"], mane=MANE, n_cds_exons=ncds, cds_length=cds_len,
                       n_hc_plof=len(P), n_hc_plof_pass=int(P.passes_qc.sum()),
                       n_hc_plof_with_hom=int((P.hom > 0).sum()), total_hom=int(P.hom.sum()),
                       obs_lof=c["obs_lof"], exp_lof=c["exp_lof"], oe_lof=c["oe_lof"], oe_lof_lower=c["oe_lof_lower"],
                       oe_lof_upper=c["oe_lof_upper"])])
print(S.T.to_string(), flush=True)
write_tsv(S, "gene_summary.tsv")
