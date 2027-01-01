"""Step 03: compare the ORCS records with the authors' own files, and test the restored values.

Screen 2373 (Chen et al. 2024)
  - v3: the spreadsheet linked from the ORCS record (same bytes as version 3 of the authors' Mendeley Data deposit,
    the version the paper cites). Cell types of the log2 fold-change column and comparison with ORCS.
  - v4: the CSV that replaced it in version 4 of the deposit (11 November 2024). The restored ORCS values are compared
    with it gene by gene.
Screens 2139 and 2140 (Zhang et al. 2022, Table S1)
  - gene sheets: cell types of the log2 fold-change column and comparison with ORCS.
  - guide sheets: each guide's log2 fold change is recomputed from the stored control and treatment means as MAGeCK
    defines it, log2((treatment mean + 1) / (control mean + 1)), for guides whose two means are stored intact (as text).
    Text-stored fold changes are the positive control; integer-stored fold changes are tested after restoring the
    decimal point, and with the point one place to either side as negative controls.
  - gene level: for genes whose guides all appear in the guide sheet, the median of guide fold changes (MAGeCK's
    default gene-level fold change) is compared with the gene-level value.

Writes results/source_checks.tsv, results/guide_recompute.tsv (for the figures) and results/numbers_03.json.
"""
import csv
import datetime
import hashlib
import json
import math
import re
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

import openpyxl

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (MENDELEY_V3_META, MENDELEY_V4_META, RES, SRC_2373_V3, SRC_2373_V4, ZHANG_XLS,  # noqa: E402
                    ZHANG_XLS_ORCS, dump, import_xlrd, is_lost, read_orcs, restore, to_float, write_tsv)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def mendeley_sha(meta_path, filename):
    files = json.load(open(meta_path))
    hits = [f["content_details"]["sha256_hash"] for f in files if f["filename"] == filename]
    if len(hits) != 1:
        raise RuntimeError(f"{filename} not listed once in {meta_path}")
    return hits[0]


def decimals_of(s):
    s = s.strip().lstrip("-")
    if "e" in s.lower():
        return None
    return len(s.split(".")[1]) if "." in s else 0


def half_unit(s):
    """Half a unit in the last written digit of a number written as text (handles E notation)."""
    s = s.strip().lstrip("-")
    m = re.match(r"^(\d+)(?:\.(\d+))?(?:[eE]([-+]?\d+))?$", s)
    if not m:
        return None
    dec = len(m.group(2) or "")
    exp = int(m.group(3) or 0)
    return 0.5 * 10 ** (exp - dec)


def orcs_maps(sid, col):
    rows = read_orcs(sid)
    by_sym, by_alias = {}, defaultdict(list)
    for r in rows:
        by_sym.setdefault(r["OFFICIAL_SYMBOL"], r)
        for a in r["ALIASES"].split("|"):
            if a and a != "-":
                by_alias[a].append(r)
    return rows, by_sym, by_alias


def mir_symbols(g):
    """HGNC symbols for a miRBase-style microRNA ID: hsa-mir-1254-2 -> MIR1254-2; hsa-mir-5692c-1 -> MIR5692C-1 and
    MIR5692C1. ORCS lists some microRNA genes only under the HGNC symbol, with no miRBase alias."""
    m = re.fullmatch(r"hsa-mir-(.+)", g, re.I)
    if not m:
        return []
    s = "MIR" + m.group(1).upper()
    return list(dict.fromkeys([s, re.sub(r"(?<=[A-Z])-(?=\d)", "", s)]))


def check_2373(out, table):
    rows, by_sym, by_alias = orcs_maps("2373", "SCORE.2")
    # ---- v3 (ORCS-hosted source file)
    d = {"v3_sha256": sha256(SRC_2373_V3)}
    d["v3_sha256_equals_mendeley_v3"] = d["v3_sha256"] == mendeley_sha(MENDELEY_V3_META, "TKO_V3 screen in SK-N-DZ.xlsx")
    wb = openpyxl.load_workbook(SRC_2373_V3, read_only=True, data_only=True)
    d["v3_sheets"] = wb.sheetnames
    ws = wb["Figure 1E"]
    it = ws.iter_rows(values_only=True)
    hdr = [str(h).strip() for h in next(it)]
    li, si, gi = hdr.index("neg|lfc"), hdr.index("neg|score"), hdr.index("symbol")
    v3 = []
    for r in it:
        sym, cell, score = str(r[gi]), r[li], r[si]
        if isinstance(cell, bool):
            raise RuntimeError("boolean cell")
        if isinstance(cell, (datetime.datetime, datetime.date)):
            kind, val = "date", None
        elif isinstance(cell, (int, float)):
            kind, val = "number", float(cell)
        elif isinstance(cell, str):
            kind, val = "text", to_float(cell)
        else:
            kind, val = "empty", None
        v3.append((sym, kind, val, cell, score))
    wb.close()
    d["v3_rows"] = len(v3)
    d["v3_lfc_kinds"] = dict(sorted(Counter(k for _, k, _, _, _ in v3).items()))
    lost3 = [x for x in v3 if x[1] == "number" and is_lost(x[2])]
    d["v3_lost_numbers"] = len(lost3)
    d["v3_small_numbers"] = sorted(f"{x[0]} {x[3]}" for x in v3 if x[1] == "number" and not is_lost(x[2]))
    d["v3_text_ge1"] = sorted(f"{x[0]} {x[3]}" for x in v3 if x[1] == "text" and x[2] is not None and abs(x[2]) >= 1)
    d["v3_text_abs_max"] = max(abs(x[2]) for x in v3 if x[1] == "text" and x[2] is not None)
    d["v3_date_cells"] = sorted(f"{x[0]} {x[3]}" for x in v3 if x[1] == "date")
    d["v3_score_gt1"] = sorted(f"{x[0]} {x[4]}" for x in v3 if to_float(x[4]) is not None and to_float(x[4]) > 1)
    # ORCS against v3, by symbol
    same_lost, n_lost_aligned, ok_match, ok_n = 0, 0, 0, 0
    for sym, kind, val, cell, _ in v3:
        r = by_sym.get(sym)
        if r is None or val is None:
            continue
        ov = to_float(r["SCORE.2"])
        if ov is None:
            continue
        if kind == "number" and is_lost(val):
            n_lost_aligned += 1
            same_lost += int(ov == val)
        else:
            ok_n += 1
            ok_match += int(abs(ov - val) <= 1e-3)
    d["v3_lost_aligned_to_orcs"] = n_lost_aligned
    d["v3_lost_identical_in_orcs"] = same_lost
    d["v3_intact_aligned"] = ok_n
    d["v3_intact_match_pct"] = 100 * ok_match / ok_n
    # ---- v4 (replacement CSV)
    d["v4_sha256"] = sha256(SRC_2373_V4)
    d["v4_sha256_equals_mendeley_v4"] = d["v4_sha256"] == mendeley_sha(MENDELEY_V4_META, "TKO_library_Figure 1E.csv")
    v4_names = sorted(f["filename"] for f in json.load(open(MENDELEY_V4_META)))
    v3_names = sorted(f["filename"] for f in json.load(open(MENDELEY_V3_META)))
    d["mendeley_v3_files"], d["mendeley_v4_files"] = v3_names, v4_names
    with open(SRC_2373_V4, newline="") as fh:
        rd = csv.reader(fh, delimiter=";")
        h4 = next(rd)
        rows4 = [dict(zip(h4, r)) for r in rd]
    d["v4_rows"] = len(rows4)
    d["v4_header"] = h4
    v4 = {}
    for r in rows4:
        v4.setdefault(r["id"], r)
    v4_lfc = [to_float(r["neg|lfc"]) for r in rows4]
    d["v4_n_abs_gt_100"] = sum(1 for v in v4_lfc if v is not None and abs(v) > 100)
    d["v4_n_abs_ge1"] = sum(1 for v in v4_lfc if v is not None and abs(v) >= 1)
    d["v4_abs_max"] = max(abs(v) for v in v4_lfc if v is not None)
    d["v4_rps29"] = v4["RPS29"]["neg|lfc"]
    d["v4_dec_row"] = {k: v4["Dec"][k] for k in ("neg|score", "neg|rank", "neg|lfc", "pos|score")}
    # v3 against v4: lost cells restored, intact cells identical
    n, eq = 0, 0
    for sym, kind, val, cell, _ in lost3:
        if sym in v4:
            n += 1
            eq += int(abs(restore(val) - to_float(v4[sym]["neg|lfc"])) < 1e-9)
    d["v3_lost_in_v4"], d["v3_lost_restored_equals_v4"] = n, eq
    n, eq = 0, 0
    for sym, kind, val, cell, _ in v3:
        if kind == "text" and val is not None and sym in v4:
            n += 1
            eq += int(cell.strip() == v4[sym]["neg|lfc"].strip())
    d["v3_text_in_v4"], d["v3_text_identical_in_v4"] = n, eq
    # ORCS (stored, restored) against v4
    n_lost, eq_lost, alias_lost, n_ok, eq_ok, differ = 0, 0, [], 0, 0, []
    for r in rows:
        ov = to_float(r["SCORE.2"])
        if ov is None:
            continue
        key = r["OFFICIAL_SYMBOL"] if r["OFFICIAL_SYMBOL"] in v4 else None
        if is_lost(ov):
            if key is None:
                cands = [a for a in r["ALIASES"].split("|") if a in v4]
                if len(cands) == 1:
                    alias_lost.append(f"{r['OFFICIAL_SYMBOL']} ({cands[0]})")
                    key = cands[0]
            if key is None:
                continue
            n_lost += 1
            ok = abs(restore(ov) - to_float(v4[key]["neg|lfc"])) < 1e-9
            eq_lost += int(ok)
            table.append(["2373", r["OFFICIAL_SYMBOL"], key, r["SCORE.2"], f"{restore(ov):.4f}", v4[key]["neg|lfc"], int(ok)])
        elif key is not None and r is by_sym.get(r["OFFICIAL_SYMBOL"]):
            vv = to_float(v4[key]["neg|lfc"])
            if vv is None:
                continue
            n_ok += 1
            eq_ok += int(abs(ov - vv) < 1e-6)
            if abs(ov - vv) >= 1e-6:
                differ.append([r["OFFICIAL_SYMBOL"], r["SCORE.2"], v4[key]["neg|lfc"], round(ov / vv, 4) if vv else None])
    d["orcs_lost_ratio_powers_of_ten"] = sorted({round(math.log10(float(r[3]) / float(r[5]))) for r in table
                                                 if r[0] == "2373"})
    d["orcs_lost_ratio_exact"] = all(abs(float(r[3]) / float(r[5]) - 10 ** round(math.log10(float(r[3]) / float(r[5]))))
                                     < 1e-6 * 10 ** 4 for r in table if r[0] == "2373")
    d["orcs_lost_compared_with_v4"] = n_lost
    d["orcs_lost_restored_equals_v4"] = eq_lost
    d["orcs_lost_matched_by_alias"] = sorted(alias_lost)
    # per-gene table for the figures (genes present once in ORCS and in v4) and a few example rows
    pairs = []
    for sym, r in sorted(by_sym.items()):
        ov = to_float(r["SCORE.2"])
        if ov is None or sym not in v4:
            continue
        vv = to_float(v4[sym]["neg|lfc"])
        if vv is None:
            continue
        pairs.append([sym, repr(ov), repr(vv), int(is_lost(ov))])
    write_tsv(RES / "orcs_vs_v4_2373.tsv", ["gene", "orcs_stored", "authors_v4", "lost"], pairs)
    v3d = {x[0]: x for x in v3}
    ex = []
    for g in ("PTEN", "PRDX6", "WDR82", "RPS29"):
        cell = v3d[g][3]
        cell = cell.date().isoformat() if isinstance(cell, datetime.datetime) else str(cell)
        ex.append([g, v4[g]["neg|lfc"], cell, by_sym[g]["SCORE.2"]])
    write_tsv(RES / "examples_2373.tsv", ["gene", "authors_v4", "authors_v3_cell", "orcs"], ex)
    d["examples"] = ex
    d["orcs_intact_compared_with_v4"] = n_ok
    d["orcs_intact_differ_from_v4"] = sorted(differ)  # [gene, ORCS value, authors' v4 value, ratio]
    d["orcs_intact_equals_v4_pct"] = 100 * eq_ok / n_ok
    out["2373"] = d
    print("2373", {k: v for k, v in d.items() if not isinstance(v, (list, dict))})


def sheet_rows(sh, hdr_row):
    hdr = [str(x) for x in sh.row_values(hdr_row)]
    for i in range(hdr_row + 1, sh.nrows):
        yield hdr, sh.row(i)


def cell_kind(c, xlrd):
    if c.ctype == xlrd.XL_CELL_TEXT:
        return "text"
    if c.ctype == xlrd.XL_CELL_NUMBER:
        return "number"
    if c.ctype in (xlrd.XL_CELL_EMPTY, xlrd.XL_CELL_BLANK):
        return "empty"
    return f"type{c.ctype}"


def check_zhang(out, table, guide_rows):
    xlrd = import_xlrd()
    bk = xlrd.open_workbook(str(ZHANG_XLS), on_demand=True)
    out["zhang_sheets"] = bk.sheet_names()
    for arm, sid, gsheet, ssheet in (("cd8", "2139", "CD8 T_D10.gene_Summary", "CD8 T_D10.sgRNA_Summary"),
                                     ("nk", "2140", "NK_D10.gene_Summary", "NK_D10.sgRNA_Summary")):
        rows, by_sym, by_alias = orcs_maps(sid, "SCORE.5")
        d = {}
        # ---- gene sheet (row 0 is a title, row 1 the header)
        sh = bk.sheet_by_name(gsheet)
        genes = {}
        kinds = Counter()
        num_total = 0
        for hdr, r in sheet_rows(sh, 1):
            g = str(r[hdr.index("id")].value)
            c = r[hdr.index("neg.lfc")]
            k = cell_kind(c, xlrd)
            kinds[k] += 1
            val = float(c.value) if k == "number" else to_float(c.value)
            raw = repr(c.value) if k == "number" else str(c.value)
            num_total += int(r[hdr.index("num")].value)
            genes[g] = (k, val, raw, int(r[hdr.index("num")].value))
        d["gene_rows"] = len(genes)
        d["gene_lfc_kinds"] = dict(sorted(kinds.items()))
        d["gene_guides_listed"] = num_total
        lost = {g: x for g, x in genes.items() if x[0] == "number" and is_lost(x[1])}
        d["gene_lost_numbers"] = len(lost)
        d["gene_small_numbers"] = sorted(f"{g} {x[2]}" for g, x in genes.items() if x[0] == "number" and not is_lost(x[1]))
        txt = [(g, x) for g, x in genes.items() if x[0] == "text" and x[1] is not None]
        d["gene_text_abs_max"] = max(abs(x[1]) for g, x in txt)
        d["gene_text_ge1"] = sum(1 for g, x in txt if abs(x[1]) >= 1)
        # against ORCS
        same_sym, same_alias, same_mir, alias_names, mir_names, missing = 0, 0, 0, [], [], []
        for g, x in sorted(lost.items()):
            r = by_sym.get(g)
            if r is not None and to_float(r["SCORE.5"]) == x[1]:
                same_sym += 1
                table.append([sid, g, g, r["SCORE.5"], f"{restore(x[1]):.4f}", x[2], 1])
                continue
            cands = [rr for rr in by_alias.get(g, []) if to_float(rr["SCORE.5"]) == x[1]]
            if cands:
                same_alias += 1
                alias_names.append(f"{g} ({cands[0]['OFFICIAL_SYMBOL']})")
                table.append([sid, cands[0]["OFFICIAL_SYMBOL"], g, cands[0]["SCORE.5"], f"{restore(x[1]):.4f}", x[2], 1])
                continue
            cands = [by_sym[m] for m in mir_symbols(g) if m in by_sym and to_float(by_sym[m]["SCORE.5"]) == x[1]]
            if cands:
                same_mir += 1
                mir_names.append(f"{g} ({cands[0]['OFFICIAL_SYMBOL']})")
                table.append([sid, cands[0]["OFFICIAL_SYMBOL"], g, cands[0]["SCORE.5"], f"{restore(x[1]):.4f}", x[2], 1])
            else:
                missing.append(g)
        d["gene_lost_identical_in_orcs_by_symbol"] = same_sym
        d["gene_lost_identical_in_orcs_by_alias"] = same_alias
        d["gene_lost_identical_in_orcs_by_mirna_symbol"] = same_mir
        d["gene_lost_alias_examples"] = alias_names
        d["gene_lost_mirna_symbol_examples"] = mir_names
        d["gene_lost_not_found_in_orcs"] = missing
        d["examples"] = [f"{g} {genes[g][2]}" for g in ("RNF31", "JAK1", "GNB2L1", "TRAF2") if g in genes]
        # other number-typed cells (genuine decimals stored as numbers): how ORCS shows them. The ORCS row is found by
        # official symbol, then by a unique alias, then by the HGNC symbol of a microRNA ID.
        small = [(g, x) for g, x in sorted(genes.items()) if x[0] == "number" and not is_lost(x[1])]
        n_sm, n_round2 = 0, 0
        for g, x in small:
            r = by_sym.get(g)
            if r is None and len(by_alias.get(g, [])) == 1:
                r = by_alias[g][0]
            if r is None:
                r = next((by_sym[m] for m in mir_symbols(g) if m in by_sym), None)
            if r is None:
                continue
            n_sm += 1
            n_round2 += int(abs(to_float(r["SCORE.5"]) - round(x[1], 2)) < 1e-9)
        d["gene_small_numbers_in_orcs"] = n_sm
        d["gene_small_numbers_orcs_rounded_2dp"] = n_round2
        # ---- guide sheet
        sh = bk.sheet_by_name(ssheet)
        d["guide_sheet_nrows"] = sh.nrows
        guides = []
        gk = Counter()
        for hdr, r in sheet_rows(sh, 0):
            cm, tm, lf = r[hdr.index("control_mean")], r[hdr.index("treat_mean")], r[hdr.index("LFC")]
            kc, kt, kl = cell_kind(cm, xlrd), cell_kind(tm, xlrd), cell_kind(lf, xlrd)
            gk[kl] += 1
            guides.append((str(r[hdr.index("sgrna")].value), str(r[hdr.index("Gene")].value), kc, cm.value, kt, tm.value,
                           kl, lf.value))
        d["guide_rows"] = len(guides)
        d["guide_unique"] = len({x[0] for x in guides})
        d["guide_lfc_kinds"] = dict(sorted(gk.items()))
        d["guide_lfc_lost_numbers"] = sum(1 for x in guides if x[6] == "number" and is_lost(float(x[7])))
        d["guide_mean_number_cells"] = sum((x[2] == "number") + (x[4] == "number") for x in guides)
        d["guide_mean_text_cells"] = sum((x[2] == "text") + (x[4] == "text") for x in guides)
        # recomputation where both means are intact (text)
        res = {"text": [0, 0], "lost": [0, 0], "lost_x10": [0, 0], "lost_div10": [0, 0]}
        for sg, gene, kc, cm, kt, tm, kl, lf in guides:
            if kc != "text" or kt != "text":
                continue
            c, t = to_float(cm), to_float(tm)
            if c is None or t is None:
                continue
            calc = math.log2((t + 1) / (c + 1))
            # rounding of the two stored means, propagated to the log ratio
            hc, ht = half_unit(str(cm)), half_unit(str(tm))
            if hc is None or ht is None:
                continue
            mean_err = (ht / (t + 1) + hc / (c + 1)) / math.log(2)
            if kl == "text":
                v, hl = to_float(lf), half_unit(str(lf))
                if v is None or hl is None:
                    continue
                ok = abs(calc - v) <= hl + mean_err + 1e-9
                res["text"][0] += 1
                res["text"][1] += int(ok)
                guide_rows.append([sid, sg, gene, "text", lf, f"{v:.6g}", f"{calc:.6f}", int(ok)])
            elif kl == "number" and is_lost(float(lf)):
                v = restore(float(lf))
                dec = len(str(int(abs(float(lf))))) - 1
                tol = 0.5 * 10 ** (-dec) + mean_err + 1e-9
                ok = abs(calc - v) <= tol
                res["lost"][0] += 1
                res["lost"][1] += int(ok)
                for key, f in (("lost_x10", 10.0), ("lost_div10", 0.1)):
                    res[key][0] += 1
                    res[key][1] += int(abs(calc - v * f) <= 0.5 * 10 ** (-dec) * f + mean_err + 1e-9)
                guide_rows.append([sid, sg, gene, "lost", repr(float(lf)), f"{v:.6g}", f"{calc:.6f}", int(ok)])
        for k, (n, m) in res.items():
            d[f"guide_recompute_{k}_n"] = n
            d[f"guide_recompute_{k}_match"] = m
            d[f"guide_recompute_{k}_pct"] = 100 * m / n if n else None
        # gene level: median of guide fold changes for genes whose guides are all present
        by_gene = defaultdict(list)
        for sg, gene, kc, cm, kt, tm, kl, lf in guides:
            if kl == "text":
                v = to_float(lf)
            elif kl == "number":
                v = restore(float(lf))
            else:
                v = None
            if v is not None:
                by_gene[gene].append(v)
        gl = {"text": [0, 0, 0], "lost": [0, 0, 0]}
        for g, (k, val, raw, num) in genes.items():
            vs = by_gene.get(g, [])
            if num < 2 or len(vs) != num or val is None:
                continue
            if k == "text":
                key, target, dec = "text", val, decimals_of(raw)
            elif k == "number" and is_lost(val):
                key, target, dec = "lost", restore(val), len(str(int(abs(val)))) - 1
            else:
                continue
            if dec is None:
                continue
            tol = 0.5 * 10 ** (-dec) + 1e-4
            gl[key][0] += 1
            gl[key][1] += int(abs(statistics.median(vs) - target) <= tol)
            gl[key][2] += int(abs(statistics.mean(vs) - target) <= tol)
        for k, (n, m_med, m_mean) in gl.items():
            d[f"gene_median_{k}_n"] = n
            d[f"gene_median_{k}_match"] = m_med
            d[f"gene_mean_{k}_match"] = m_mean
        out[f"zhang_{arm}"] = d
        print(arm, {k: v for k, v in d.items() if not isinstance(v, (list, dict))})
    # the copy of Table S1 linked from ORCS: same cells in every sheet?
    bo = xlrd.open_workbook(str(ZHANG_XLS_ORCS), on_demand=True)
    same, total = 0, 0
    for sn in bk.sheet_names():
        a, b = bk.sheet_by_name(sn), bo.sheet_by_name(sn)
        if (a.nrows, a.ncols) != (b.nrows, b.ncols):
            continue
        for i in range(a.nrows):
            ra, rb = a.row(i), b.row(i)
            for ca, cb in zip(ra, rb):
                total += 1
                same += int(ca.ctype == cb.ctype and ca.value == cb.value)
    out["zhang_orcs_copy_same_sheets"] = bo.sheet_names() == bk.sheet_names()
    out["zhang_orcs_copy_cells"] = total
    out["zhang_orcs_copy_cells_identical"] = same
    bo.release_resources()
    bk.release_resources()


def main():
    out, table, guide_rows = {}, [], []
    check_2373(out, table)
    check_zhang(out, table, guide_rows)
    out["zhang_xls_sha256"] = sha256(ZHANG_XLS)
    out["zhang_orcs_copy_sha256"] = sha256(ZHANG_XLS_ORCS)
    table.sort(key=lambda r: (r[0], r[1]))
    write_tsv(RES / "source_checks.tsv",
              ["screen", "orcs_gene", "author_gene", "orcs_value", "restored", "author_value", "match"], table)
    guide_rows.sort(key=lambda r: (r[0], r[1]))
    write_tsv(RES / "guide_recompute.tsv",
              ["screen", "guide", "gene", "lfc_cell", "lfc_as_stored", "lfc_read", "lfc_recomputed", "match"], guide_rows)
    dump(out, RES / "numbers_03.json")


if __name__ == "__main__":
    main()
