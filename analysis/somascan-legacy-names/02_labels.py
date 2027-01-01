"""Step 2: compare the printed name of every reagent in the 2026 nomination tables with three annotation sources.

For each of the 410 reagents in Wang et al. 2026 Supplementary Data 38 (label "<SeqId>_<gene>_<protein name>"), the
printed gene is compared with
  (A) the study's own reagent table, Supplementary Data 36 (Gene column, with its Remark),
  (B) Eldjarn et al. 2023 Supplementary Table 2 (SomaScan assays, gene_name), and
  (C) the SomaLogic menus in SomaScan.db 0.99.10 (probe -> Entrez gene -> HGNC symbol; v4.0, v4.1, v5.0 flags).
A printed gene counts as supported by a source if the label remainder starts with that source's symbol, or if HGNC
(approved, previous and alias symbols) resolves the printed token to that symbol. A reagent is a conflict when neither
(A) nor (B) supports the printed gene. Outputs: results/label_sweep.tsv (one row per reagent),
results/printed_gene_reagents.tsv (every reagent in any source that maps to SCGB1A1, SEMG2 or CTSL), and
results/label_summary.tsv. Data 37 (colocalisation pQTL rows) and Data 39 (druggability) are checked for consistency.
"""
import collections
import re
import sqlite3
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CONFLICT, DL, RES, TAB, read_tsv, write_tsv  # noqa: E402


def norm(s):
    return re.sub(r"[-_\s]+", "_", s.strip().upper())


# HGNC symbols, previous symbols and aliases
hg = read_tsv(DL / "hgnc" / "hgnc_complete_set.txt")
sym2rec, entrez2sym, other2sym = {}, {}, collections.defaultdict(set)
for r in hg:
    sym2rec[norm(r["symbol"])] = r
    if r["entrez_id"]:
        entrez2sym[r["entrez_id"]] = r["symbol"]
    for k in ("prev_symbol", "alias_symbol"):
        for a in r[k].strip('"').split("|"):
            if a:
                other2sym[norm(a)].add(r["symbol"])


def approved(tok):
    n = norm(tok)
    if n in sym2rec:
        return {sym2rec[n]["symbol"]}, "approved"
    if n in other2sym:
        return set(other2sym[n]), "previous or alias"
    return set(), "unknown"


def label_token(rest):
    """Gene symbol at the start of a label remainder: the longest underscore prefix that HGNC knows (HLA_DQA2 etc.)."""
    toks = rest.split("_")
    for k in (3, 2, 1):
        cand = "_".join(toks[:k])
        a, how = approved(cand)
        if a:
            return cand, a, how
    return toks[0], set(), "unknown"


def supported(rest, syms):
    R = norm(rest)
    return any(norm(s) and (R == norm(s) or R.startswith(norm(s) + "_")) for s in syms)


def parse(protein):
    m = re.match(r"^(\d+_\d+)_(.*)$", protein)
    if not m:
        raise ValueError(f"cannot parse reagent label {protein!r}")
    return m.group(1), m.group(2)


# (A) Data 36, (B) Eldjarn ST2, (C) SomaScan.db
d36 = {r["SeqId"]: r for r in read_tsv(TAB / "wang_S36.tsv") if r["SeqId"]}
st2 = {r["seqid"].replace("SeqId.", "").replace("-", "_"): r for r in read_tsv(TAB / "eld_ST2.tsv")}
db = DL / "somascandb" / "SomaScan.db" / "inst" / "extdata" / "SomaScan.sqlite"
con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
sdb = collections.defaultdict(set)
for pid, gid in con.execute("select probe_id, gene_id from probes"):
    if gid:
        sdb[pid.replace("-", "_")].add(gid)
menu = {pid.replace("-", "_"): (v40, v41, v50) for pid, v40, v41, v50 in con.execute("select probe_id, v4_0, v4_1, v5_0 from map_menu")}

s38, s39 = read_tsv(TAB / "wang_S38.tsv"), read_tsv(TAB / "wang_S39.tsv")
lab38, rows38 = {}, collections.Counter()
for r in s38:
    sid, rest = parse(r["Protein"])
    if sid in lab38 and lab38[sid] != rest:
        raise ValueError(f"Data 38 prints two labels for {sid}: {lab38[sid]} and {rest}")
    lab38[sid] = rest
    rows38[sid] += 1
lab39 = dict(parse(r["Protein"]) for r in s39)
print(f"Data 38: {len(s38)} rows, {len(lab38)} reagents; Data 39: {len(s39)} rows, {len(lab39)} reagents")

out = []
for sid in sorted(lab38, key=lambda s: [int(x) for x in s.split("_")]):
    rest = lab38[sid]
    gA = d36[sid]["Gene"] if sid in d36 else ""
    gB = st2[sid]["gene_name"].split() if sid in st2 else []
    gC = sorted(entrez2sym.get(e, "entrez:" + e) for e in sdb.get(sid, []))
    tok, tok_appr, how = label_token(rest)
    okA = supported(rest, [gA]) or bool(tok_appr & {gA})
    okB = supported(rest, gB) or bool(tok_appr & set(gB))
    okC = supported(rest, gC) or bool(tok_appr & set(gC))
    # agreement that needs an HGNC rename (printed symbol is a previous symbol or alias of a source's symbol)
    renamed = any(ok and not supported(rest, g) for ok, g in ((okA, [gA]), (okB, gB), (okC, gC)) if g)
    if okA and okB:
        cls = "agree" if (okC or not gC) else "agree_not_vendor"
    elif not okA and not okB:
        cls = "conflict"
    else:
        cls = "partial"
    m = menu.get(sid, ("", "", ""))
    out.append({
        "SeqId": sid, "printed_label": rest, "printed_gene": tok, "printed_gene_HGNC": "|".join(sorted(tok_appr)),
        "printed_gene_status": how, "D36_gene": gA, "D36_remark": d36.get(sid, {}).get("Remark", ""),
        "D36_uniprot": d36.get(sid, {}).get("UniProt", ""), "ST2_gene": " ".join(gB),
        "ST2_uniprot": st2.get(sid, {}).get("uniprot", ""), "vendor_gene": "|".join(gC),
        "vendor_entrez": "|".join(sorted(sdb.get(sid, []))),
        "menu_v4.0": m[0], "menu_v4.1": m[1], "menu_v5.0": m[2],
        "supported_D36": okA, "supported_ST2": okB, "supported_vendor": okC, "via_HGNC_rename": renamed,
        "class": cls, "data38_rows": rows38[sid], "data39_label_same": lab39.get(sid) == rest,
    })
write_tsv(RES / "label_sweep.tsv", out)

cls = collections.Counter(r["class"] for r in out)
conf = [r for r in out if r["class"] == "conflict"]
print("classes:", dict(cls))
for r in conf:
    print("  conflict", r["SeqId"], r["printed_label"], "| D36", r["D36_gene"], r["D36_remark"], "| ST2", r["ST2_gene"],
          "| vendor", r["vendor_gene"], r["vendor_entrez"], "menus", r["menu_v4.0"], r["menu_v4.1"], r["menu_v5.0"], "| rows", r["data38_rows"])
expected = {(s, p, g) for s, p, g in CONFLICT}
found = {(r["SeqId"], r["printed_gene"], r["D36_gene"]) for r in conf}
if found != expected:
    print("WARNING: conflict set differs from the three expected (common.CONFLICT):", found ^ expected)

# Every reagent in any source whose gene is one of the three printed genes
printed_genes = {p for _, p, _ in CONFLICT}
hits = []
for sid, r in d36.items():
    if r["Gene"] in printed_genes:
        hits.append({"source": "Wang Data 36", "SeqId": sid, "gene": r["Gene"]})
for sid, r in st2.items():
    for g in r["gene_name"].split():
        if g in printed_genes:
            hits.append({"source": "Eldjarn ST2", "SeqId": sid, "gene": g})
for sid, ents in sdb.items():
    for e in ents:
        if entrez2sym.get(e) in printed_genes:
            hits.append({"source": "SomaScan.db", "SeqId": sid, "gene": entrez2sym[e]})
for fn, name in (("SomaScan_5k_seqIDs_EntrezIDs_targFullNames.txt", "5k menu file"),
                 ("SomaScan_7k_seqIDs_EntrezIDs_targFullNames.txt", "7k menu file"),
                 ("SomaScan_11k_seqIDs_EntrezIDs_targFullNames.txt", "11k menu file")):
    with open(DL / "somascandb" / "SomaScan.db" / "inst" / "extdata" / fn) as f:   # no header: SeqId, Entrez, name
        rows = [line.rstrip("\n").split("\t") for line in f if line.strip()]
    for r in rows:
        for e in re.split(r"[|,;\s]+", r[1] if len(r) > 1 else ""):
            if entrez2sym.get(e) in printed_genes:
                hits.append({"source": name, "SeqId": r[0], "gene": entrez2sym[e]})
    print(f"{name}: {len(rows)} reagents read")
write_tsv(RES / "printed_gene_reagents.tsv", hits or [{"source": "none", "SeqId": "", "gene": ""}], ["source", "SeqId", "gene"])
print("reagents mapping to SCGB1A1, SEMG2 or CTSL in any source:", len(hits))

# Gene counts: measured genes (Data 36) versus printed genes
measured = {r["D36_gene"] for r in out}
# genes by printed label: a renamed symbol (HGNC) counts as its Data 36 gene; a conflicting label as a separate gene
printed_n = len({(r["D36_gene"] if r["class"] != "conflict" else "printed:" + r["printed_gene"]) for r in out})

# Data 36 remark "annotation added"
remark = [r for r in d36.values() if "annotation added" in r.get("Remark", "").lower()]
remark_in_410 = [r["SeqId"] for r in remark if r["SeqId"] in lab38]
write_tsv(RES / "annotation_added.tsv",
          [{"SeqId": r["SeqId"], "gene": r["Gene"], "uniprot": r["UniProt"], "in_nomination_tables": r["SeqId"] in lab38}
           for r in sorted(remark, key=lambda r: r["SeqId"])])

# Data 37 pQTL rows: names compared with Data 36
s37 = [r for r in read_tsv(TAB / "wang_S37.tsv") if r["QTL"] == "pQTL"]
s37_ids = {r["Protein code/Ensembl gene id"].strip() for r in s37}
s37_conf = 0
for r in s37:
    sid, nm = r["Protein code/Ensembl gene id"].strip(), r["Protein name/gene name"].strip()
    g = d36.get(sid, {}).get("Gene", "")
    if not supported(nm, [g]) and g not in approved(nm)[0] and nm.upper() not in {x.upper() for x in [d36.get(sid, {}).get("Protein (short name)", "")]}:
        s37_conf += 1

summary = [
    ("data38_rows", len(s38)), ("data38_reagents", len(lab38)), ("data39_reagents", len(lab39)),
    ("data39_labels_identical", sum(r["data39_label_same"] for r in out)),
    ("n_agree", cls.get("agree", 0)), ("n_conflict", cls.get("conflict", 0)), ("n_partial", cls.get("partial", 0)),
    ("n_agree_not_vendor", cls.get("agree_not_vendor", 0)),
    ("n_agree_via_HGNC_rename", sum(1 for r in out if r["class"] == "agree" and r["via_HGNC_rename"] == True)),
    ("conflict_rows", sum(r["data38_rows"] for r in conf)),
    ("data36_reagents", len(d36)), ("data36_annotation_added", len(remark)), ("annotation_added_in_410", len(remark_in_410)),
    ("st2_reagents", len(st2)), ("vendor_probes", len(sdb)),
    ("reagents_mapping_to_printed_genes", len(hits)),
    ("genes_measured", len(measured)), ("genes_by_printed_label", printed_n),
    ("data37_pqtl_rows", len(s37)), ("data37_reagents", len(s37_ids)),
    ("data37_three_present", sum(1 for s, _, _ in CONFLICT if s in s37_ids)),
]
write_tsv(RES / "label_summary.tsv", [{"quantity": k, "value": v} for k, v in summary])
for k, v in summary:
    print(f"{k}\t{v}")
print("annotation added among the 410:", remark_in_410)
print("agree via HGNC rename:", [(r["SeqId"], r["printed_gene"], r["D36_gene"]) for r in out if r["class"] == "agree" and r["via_HGNC_rename"] == True])
