"""Step 1: CAPN2 loss-of-function variants in gnomAD v4.1 and those that carry homozygotes.

Reads the gnomAD gene, transcript, and variant answers and writes
  results/hc_plof_variants.tsv   every high-confidence (LOFTEE HC) pLoF variant of CAPN2 with allele and homozygote
                                 counts, coding position on the MANE Select transcript, and a quality-filter flag
  results/homozygote_vetting.tsv the checks applied to each variant with a homozygote:
     HC on MANE Select, a predicted protein change for frameshift and stop variants (HGVSp), no LOFTEE filter or flag,
     no filter in the call set that holds the homozygotes, not in the last coding exon or the last 50 coding bases of
     the penultimate exon, length of the exon whose splice donor is hit, SpliceAI/Pangolin scores, and heterozygote
     allele balance (share between 0.35 and 0.65, and share below 0.40)
  results/variant_frequencies.tsv allele frequency of the frameshift p.Ser462AlafsTer44 and the missense p.Leu600Pro in
                                 gnomAD exomes overall, in the Finnish group, and in the non-Finnish European group
  results/pext_tissues.tsv       pext by GTEx tissue for the region that holds the frameshift p.Ser462AlafsTer44
  results/gene_summary.tsv       constraint and counts for the gene
  results/exon_lengths.json      MANE Select coding exon lengths, 5' to 3'
Only totals are written for homozygotes (no ancestry breakdown of homozygote carriers).
"""
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import DUP, LOF, MANE, MISSENSE, RES, load, write_tsv  # noqa: E402

g = load("gnomad_r4_capn2_gene.json")["data"]["gene"]
if g["mane_select_transcript"]["ensembl_id"] != MANE:
    raise SystemExit(f"unexpected MANE transcript {g['mane_select_transcript']}")
tx = load("gnomad_mane_transcript.json")["data"]["transcript"]
strand = tx["strand"]
cds = sorted([e for e in tx["exons"] if e["feature_type"] == "CDS"], key=lambda e: e["start"], reverse=(strand == "-"))
ncds = len(cds)
cds_len = sum(e["stop"] - e["start"] + 1 for e in cds)
last_junction = sum(e["stop"] - e["start"] + 1 for e in cds[:-1])   # coding position of the last exon junction
RES.mkdir(parents=True, exist_ok=True)
with open(RES / "exon_lengths.json", "w") as f:
    json.dump([e["stop"] - e["start"] + 1 for e in cds], f)


def cds_index(pos, pad=0):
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
    """Coding position on the MANE CDS; splice-site positions map to the nearest exon edge (within 15 bp), otherwise
    the first coding number of the HGVS c. name."""
    p = cds_pos(pos)
    if p is not None:
        return p
    acc = 0
    for e in cds:
        n = e["stop"] - e["start"] + 1
        first, last = (e["start"], e["stop"]) if strand == "+" else (e["stop"], e["start"])
        if abs(pos - first) <= 15:
            return acc + 1
        if abs(pos - last) <= 15:
            return acc + n
        acc += n
    m = re.match(r"c\.(\d+)", hgvsc or "")
    return int(m.group(1)) if m else None


def passes_qc(v):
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
                     ac=ac(v), hom=hom(v), cds_exon=cds_index(v["pos"], pad=15),
                     coding_pos=coding_pos(v["pos"], v["hgvsc"]), passes_qc=passes_qc(v)))
P = pd.DataFrame(rows).sort_values("pos").reset_index(drop=True)
if P.coding_pos.isna().any():
    raise SystemExit(f"no coding position for {list(P[P.coding_pos.isna()].variant_id)}")
write_tsv(P, "hc_plof_variants.tsv")
with_hom = sorted(P[P.hom > 0].variant_id)
if with_hom != sorted(list(LOF.values()) + [DUP]):
    raise SystemExit(f"variants with homozygotes differ from the expected set: {with_hom}")

vet = []
for key, vid in list(LOF.items()) + [("dup_ex1", DUP)]:
    v = load(f"gnomad_r4_variant_{key}.json")["data"]["variant"]
    m = [t for t in v["transcript_consequences"] if t["transcript_id"] == MANE]
    if len(m) != 1:
        raise SystemExit(f"{vid}: no MANE consequence")
    m = m[0]
    pos = v["pos"]
    ex, ge = v["exome"] or {}, v["genome"] or {}
    i = cds_index(pos, pad=15)
    cp = cds_pos(pos)
    exon_len = None
    if m["major_consequence"] == "splice_donor_variant":
        e = cds[i - 1]
        exon_len = e["stop"] - e["start"] + 1
        dist = last_junction - sum(x["stop"] - x["start"] + 1 for x in cds[:i])
    elif cp is not None:
        dist = last_junction - cp
    else:
        dist = None
    nmd_escape = (i == ncds) or (dist is not None and dist <= 50)
    held = [k for k, d in (("exome", ex), ("genome", ge)) if (d.get("homozygote_count") or 0) > 0]
    filt = ";".join(f"{k}:{','.join((ex if k == 'exome' else ge).get('filters') or [])}" for k in held
                    if (ex if k == "exome" else ge).get("filters"))
    ab = ex["quality_metrics"]["allele_balance"]["alt"]
    edges, freq = ab["bin_edges"], ab["bin_freq"]
    pred = {p["id"]: p["value"] for p in v["in_silico_predictors"]}
    needs_p = m["major_consequence"] in ("frameshift_variant", "stop_gained")
    vet.append(dict(key=key, variant_id=vid, rsid=",".join(v["rsids"]), consequence=m["major_consequence"],
                    hgvsc=m["hgvsc"].split(":")[-1], hgvsp=(m["hgvsp"] or "").split(":")[-1], lof=m["lof"],
                    lof_filter=m["lof_filter"] or "", lof_flags=m["lof_flags"] or "", cds_exon=i, n_cds_exons=ncds,
                    cds_length=cds_len, cds_pos=cp, donor_exon_length=exon_len,
                    donor_exon_frameshift=(exon_len % 3 != 0) if exon_len else None,
                    nt_to_last_junction=dist, nmd_escape=nmd_escape, protein_change_ok=(not needs_p) or bool(m["hgvsp"]),
                    hom_dataset=",".join(held), hom_dataset_filters=filt, hom=hom(v), exome_hom=ex.get("homozygote_count"),
                    genome_hom=(ge.get("homozygote_count") or 0), exome_ac=ex.get("ac"), exome_an=ex.get("an"),
                    genome_ac=ge.get("ac") or 0, genome_an=ge.get("an") or 0,
                    het_ab_n=sum(freq), het_ab_035_065=sum(f for lo, f in zip(edges[:-1], freq) if 0.35 <= lo < 0.65),
                    het_ab_below_040=sum(f for lo, f in zip(edges[:-1], freq) if lo < 0.40),
                    het_ab_below_035=sum(f for lo, f in zip(edges[:-1], freq) if lo < 0.35),
                    spliceai=pred.get("spliceai_ds_max"), pangolin=pred.get("pangolin_largest_ds"),
                    cadd=pred.get("cadd")))
Vt = pd.DataFrame(vet)
Vt["passes"] = ((Vt.lof == "HC") & (Vt.lof_filter == "") & (Vt.lof_flags == "") & (Vt.hom_dataset_filters == "")
                & ~Vt.nmd_escape & Vt.protein_change_ok)
Vt["ab_ok"] = Vt.het_ab_035_065 / Vt.het_ab_n >= 0.8
print(Vt.T.to_string(), flush=True)
write_tsv(Vt, "homozygote_vetting.tsv")
if list(Vt[Vt.passes].key) != list(LOF):
    raise SystemExit("vetting outcome differs from the expected three variants")

fr = []
for key, vid in (("fs462", LOF["fs462"]), ("l600p", MISSENSE)):
    v = load(f"gnomad_r4_variant_{key}.json")["data"]["variant"]
    ex = v["exome"]
    pops = {p["id"]: p for p in ex["populations"]}
    pred = {p["id"]: p["value"] for p in v["in_silico_predictors"]}
    fr.append(dict(key=key, variant_id=vid, exome_ac=ex["ac"], exome_an=ex["an"], fin_ac=pops["fin"]["ac"],
                   fin_an=pops["fin"]["an"], nfe_ac=pops["nfe"]["ac"], nfe_an=pops["nfe"]["an"],
                   fin_af=pops["fin"]["ac"] / pops["fin"]["an"], nfe_af=pops["nfe"]["ac"] / pops["nfe"]["an"],
                   revel=pred.get("revel_max"), cadd=pred.get("cadd")))
F = pd.DataFrame(fr)
print(F.T.to_string(), flush=True)
write_tsv(F, "variant_frequencies.tsv")

regs = g["pext"]["regions"]
p0 = int(LOF["fs462"].split("-")[1])
hit = [r for r in regs if r["start"] - 10 <= p0 <= r["stop"] + 10]
T = pd.DataFrame([dict(tissue=t["tissue"], pext=t["value"]) for t in hit[0]["tissues"]])
T = T.sort_values(["pext", "tissue"], ascending=[False, True]).reset_index(drop=True)
T["region_mean"] = hit[0]["mean"]
T["gene_max_region_mean"] = max(r["mean"] for r in regs)
T["vetted_region_means"] = ";".join(str(sorted({r["mean"] for r in regs if any(
    r["start"] - 10 <= int(v.split("-")[1]) <= r["stop"] + 10 for v in [x]) })) for x in LOF.values())
write_tsv(T, "pext_tissues.tsv")

c = g["gnomad_constraint"]
S = pd.DataFrame([dict(gene_id=g["gene_id"], mane=MANE, n_cds_exons=ncds, cds_length=cds_len,
                       n_hc_plof=len(P), n_hc_plof_pass=int(P.passes_qc.sum()),
                       n_hc_plof_with_hom=int((P.hom > 0).sum()), total_hom=int(P.hom.sum()),
                       obs_lof=c["obs_lof"], exp_lof=c["exp_lof"], oe_lof=c["oe_lof"], oe_lof_lower=c["oe_lof_lower"],
                       oe_lof_upper=c["oe_lof_upper"])])
print(S.T.to_string(), flush=True)
write_tsv(S, "gene_summary.tsv")
