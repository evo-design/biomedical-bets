"""Step 3: do the reagents' genetic signals sit at the printed gene or at the annotated gene?

For every one of the 410 reagents, the strongest Iceland SomaScan pQTL (Eldjarn et al. 2023 Supplementary Table 19,
-log10 P as published) is found within +-1 Mb of the transcription start site of (i) the printed gene and (ii) the gene
named in Data 36. Coordinates are GRCh38 gene records of GENCODE v44 (start for + strand genes, end for - strand
genes), matched by Ensembl gene ID (HGNC for printed genes, Data 36 for annotated genes); genes found only on
alternate contigs have no coordinate and count as "no pQTL near the gene". Calibration: the share of agreeing
reagents with a pQTL near their printed gene. Cross-platform line: the UK Biobank Olink cis lead (Supplementary
Table 21) of each of the six genes, compared with the reagent's lead. Outputs: results/pqtl_sweep.tsv,
results/pqtl_conflicts.tsv (every pQTL of the three reagents and of the separate reagents for the same proteins),
results/olink_line.tsv, results/pqtl_summary.tsv.
"""
import collections
import gzip
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CONFLICT, DL, PUBLIC, RES, TAB, WINDOW, read_tsv, write_tsv  # noqa: E402

sweep = read_tsv(RES / "label_sweep.tsv")
hg = {r["symbol"]: r for r in read_tsv(DL / "hgnc" / "hgnc_complete_set.txt")}
d36 = {r["SeqId"]: r for r in read_tsv(TAB / "wang_S36.tsv")}

# GENCODE v44 gene records
tss_by_id = {}
with gzip.open(PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.split("\t", 8)
        if p[2] != "gene":
            continue
        gid = re.search(r'gene_id "([^"]+)"', p[8]).group(1).split(".")[0]
        tss_by_id[gid] = (p[0], int(p[3]) if p[6] == "+" else int(p[4]))
print("GENCODE v44 genes:", len(tss_by_id))


def coord_printed(r):
    syms = [s for s in r["printed_gene_HGNC"].split("|") if s]
    for s in syms:
        e = hg.get(s, {}).get("ensembl_gene_id", "")
        if e in tss_by_id:
            return s, tss_by_id[e]
    return (syms[0] if syms else r["printed_gene"]), None


def coord_d36(sid):
    e = d36[sid]["Ensembl.Gene.ID"]
    for x in re.split(r"[|,\s]+", e):
        if x in tss_by_id:
            return tss_by_id[x]
    return None


st19 = collections.defaultdict(list)
for r in read_tsv(TAB / "eld_ST19.tsv"):
    st19[r["SeqId"]].append((r["chr var"], int(r["pos var"]), float(r["mLog10pval adj"]), r["variant"], r["cis trans"]))
floor = min(x[2] for v in st19.values() for x in v)


def best_near(rows, c):
    if c is None:
        return None
    hits = [x for x in rows if x[0] == c[0] and abs(x[1] - c[1]) <= WINDOW]
    return max(hits, key=lambda x: (x[2], -x[1])) if hits else None


out = []
for r in sweep:
    sid = r["SeqId"]
    rows = st19.get(sid, [])
    psym, pc = coord_printed(r)
    mc = coord_d36(sid)
    bp, bm = best_near(rows, pc), best_near(rows, mc)
    top = max(rows, key=lambda x: (x[2], -x[1])) if rows else None
    out.append({
        "SeqId": sid, "class": r["class"], "printed_gene": psym, "printed_chr": pc[0] if pc else "NA",
        "printed_TSS": pc[1] if pc else "NA", "measured_gene": r["D36_gene"], "measured_chr": mc[0] if mc else "NA",
        "measured_TSS": mc[1] if mc else "NA", "n_pqtl": len(rows),
        "best_near_printed_log10p": bp[2] if bp else 0, "best_near_printed": f"{bp[3]} {bp[0]}:{bp[1]}" if bp else "none",
        "best_near_measured_log10p": bm[2] if bm else 0, "best_near_measured": f"{bm[3]} {bm[0]}:{bm[1]}" if bm else "none",
        "strongest_log10p": top[2] if top else 0, "strongest": f"{top[3]} {top[0]}:{top[1]} {top[4]}" if top else "none",
        "strongest_chr": top[0] if top else "NA",
    })
write_tsv(RES / "pqtl_sweep.tsv", out)

agree = [x for x in out if x["class"] == "agree"]
near = [x for x in agree if x["best_near_printed"] != "none"]
nocoord = [x for x in agree if x["printed_chr"] == "NA"]
missing = [x for x in agree if x["best_near_printed"] == "none"]
conf = [x for x in out if x["class"] == "conflict"]
print(f"ST19 rows {sum(len(v) for v in st19.values())}, reagents {len(st19)}, reporting floor -log10P {floor}")
print(f"calibration: {len(near)}/{len(agree)} agreeing reagents have a pQTL within 1 Mb of the printed gene")
print("  without:", [(x["SeqId"], x["printed_gene"], x["printed_chr"], x["strongest"]) for x in missing])
print("  no primary-assembly coordinate:", [(x["SeqId"], x["printed_gene"]) for x in nocoord])
for x in conf:
    print("conflict", x["SeqId"], x["printed_gene"], x["printed_chr"], "| near printed:", x["best_near_printed"],
          "| near measured:", x["best_near_measured"], x["best_near_measured_log10p"], "| strongest:", x["strongest"],
          "| chromosomes:", sorted({c for c, *_ in st19[x["SeqId"]]}))

# every pQTL of the three reagents and of the separate reagents for the measured proteins (for the figure)
same_protein = {g: [x["SeqId"] for x in out if x["measured_gene"] == g and x["class"] == "agree"] for _, _, g in CONFLICT}
det = []
for sid, printed, measured in CONFLICT:
    for role, s in [("printed as " + printed, sid)] + [("labelled " + measured, s) for s in same_protein[measured]]:
        for c, pos, p, v, ct in sorted(st19[s], key=lambda x: (-x[2], x[0], x[1])):
            det.append({"group": measured, "SeqId": s, "role": role, "chr": c, "pos": pos, "log10p": p, "variant": v, "cis_trans": ct})
write_tsv(RES / "pqtl_conflicts.tsv", det)

# cross-platform line: UK Biobank Olink cis leads (ST21)
st21 = collections.defaultdict(list)
for r in read_tsv(TAB / "eld_ST21.tsv"):
    st21[r["Affected Protein Gene name"]].append(r)
olink = []
for sid, printed, measured in CONFLICT:
    x = next(y for y in out if y["SeqId"] == sid)
    lead = best_near(st19[sid], coord_d36(sid))
    for gene, role in ((measured, "measured"), (printed, "printed")):
        rows = st21.get(gene, [])
        cis = [r for r in rows if r["CisOrTrans"] == "cis"]
        cl = max(cis, key=lambda r: (float(r["Log10 pval gc cor adj"]), -int(r["Pos"]))) if cis else None
        dist = abs(int(cl["Pos"]) - lead[1]) if (cl and lead and cl["Chrom"] == lead[0]) else "NA"
        olink.append({
            "SeqId": sid, "gene": gene, "role": role, "olink_rows": len(rows), "olink_cis_rows": len(cis),
            "olink_cis_lead": f"{cl['Chrom']}:{cl['Pos']}" if cl else "none", "olink_cis_rsid": cl["rsName"] if cl else "",
            "olink_cis_log10p": float(cl["Log10 pval gc cor adj"]) if cl else 0,
            "reagent_lead": f"{lead[0]}:{lead[1]}" if lead else "none", "reagent_lead_log10p": lead[2] if lead else 0,
            "distance_bp": dist,
        })
write_tsv(RES / "olink_line.tsv", olink)
for o in olink:
    print("olink", o)

summary = [
    ("st19_rows", sum(len(v) for v in st19.values())), ("st19_reagents", len(st19)), ("st19_floor_log10p", floor),
    ("agree_n", len(agree)), ("agree_near_printed", len(near)), ("agree_near_printed_pct", round(100 * len(near) / len(agree), 1)),
    ("agree_no_coordinate", len(nocoord)),
    ("agree_strongest_on_printed_chr", sum(1 for x in agree if x["strongest_chr"] == x["printed_chr"])),
    ("conflict_near_printed", sum(1 for x in conf if x["best_near_printed"] != "none")),
    ("conflict_near_measured", sum(1 for x in conf if x["best_near_measured"] != "none")),
    ("conflict_on_printed_chr", sum(1 for x in conf for c, *_ in st19[x["SeqId"]] if c == x["printed_chr"])),
]
write_tsv(RES / "pqtl_summary.tsv", [{"quantity": k, "value": v} for k, v in summary])
for k, v in summary:
    print(f"{k}\t{v}")
