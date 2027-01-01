#!/usr/bin/env python3
"""Step 7: reading packets for the adjudication of flags and for the open reading of unflagged records.

    python 07_packets.py build     # flagged packets (every validation-split flag) and open-reading packets
    python 07_packets.py third     # packets with the items on which the first two judgments differ
    python 07_packets.py confirm   # packets with the figures reported in the open reading, for a second judgment

A packet holds only the survival-type outcome tables of one record as printed: enrollment and, for each survival-type
outcome measure, its type, title, description, time frame, parameter and dispersion types, unit, analysis
population, groups, denominators, values with limits and comments, and statistical analyses. It carries a random
six-character ID; the registry number, record title, sponsor, flag status, and rules are not in it. Packets for
judging add a numbered list of figures to judge (for a flag, its cells). The keys that map packet IDs to records,
flags, and reading batches are written to DATA/<slug>/packet_keys/, outside the packet directory.

Open reading: 200 screenable validation records of the primary frame and 60 of the secondary frame with no flag of
any rule, and 30 hidden positives drawn from the validation records with a flag of the first or second tier,
shuffled together.

Inputs: results/all/flags.tsv and records.tsv, the frames, and for "third" and "confirm" the calls in reads/.
Outputs: DATA/<slug>/packets/{flagged,open,third,confirm}/<ID>.md and DATA/<slug>/packet_keys/*.tsv.
"""
import csv
import json
import shutil
import sys
import textwrap

import numpy as np

from common import A, RES, D, iter_frame, outcome_measures, SURV_TITLE

PK = D / "packets"
KEYS = D / "packet_keys"
READS = A / "reads"
SEEDS = dict(open_draw=20261229, hidden=20261230, ids=20261231, b3p1=20261232, b3p2=20261233, b4=20261234,
             later=20261235)
N_OPEN = {"primary": 200, "secondary": 60}
N_HIDDEN = 30
ALPHABET = list("ABCDEFGHJKLMNPQRSTUVWXYZ23456789")
MAX_BATCH = 30


# ------------------------------------------------------------------------------------------------ rendering
def _w(text, indent):
    return textwrap.fill(" ".join(str(text).split()), width=118, initial_indent=indent, subsequent_indent=indent)


def _denoms_line(block):
    out = []
    for d in block or []:
        out.append(f"{d.get('units') or 'units not given'}: " +
                   ", ".join(f"{c.get('groupId')} {c.get('value')}" for c in d.get("counts", [])))
    return "; ".join(out)


def _value(ms, disp):
    v = ms.get("value", "")
    lo, hi, sp = ms.get("lowerLimit"), ms.get("upperLimit"), ms.get("spread")
    s = str(v)
    if lo is not None or hi is not None:
        s += f" ({lo if lo is not None else '-'} to {hi if hi is not None else '-'})"
    if sp is not None:
        s += f" [spread {sp}]"
    if ms.get("comment"):
        s += f" [comment: {ms['comment']}]"
    return s


ANALYSIS_FIELDS = [("groupDescription", "comparison"), ("nonInferiorityType", "hypothesis"),
                   ("nonInferiorityComment", "hypothesis comment"), ("pValue", "p-value"),
                   ("pValueComment", "p-value comment"), ("statisticalMethod", "method"),
                   ("statisticalComment", "method comment"), ("otherAnalysisDescription", "other"),
                   ("estimateComment", "estimate comment"), ("ciLowerLimitComment", "lower limit comment"),
                   ("ciUpperLimitComment", "upper limit comment")]


def render_measure(i, om):
    lines = [f"Outcome measure {i} ({(om.get('type') or 'type not given').lower()} outcome)",
             _w(f"Title: {om.get('title')}", ""),
             _w(f"Description: {om.get('description') or '(none)'}", ""),
             _w(f"Time frame: {om.get('timeFrame') or '(none)'}", ""),
             f"Parameter: {om.get('paramType') or '(none)'}; dispersion: {om.get('dispersionType') or '(none)'}; "
             f"unit: {om.get('unitOfMeasure') or '(none)'}",
             _w(f"Analysis population: {om.get('populationDescription') or '(none)'}", ""),
             "Groups:"]
    for g in om.get("groups", []):
        desc = " ".join((g.get("description") or "").split())
        if len(desc) > 600:
            desc = desc[:600] + " [...]"
        lines.append(_w(f"{g.get('id')}  {g.get('title')}" + (f" (description: {desc})" if desc else ""), "  "))
    if om.get("denoms"):
        lines.append(_w(f"Participants analyzed ({_denoms_line(om.get('denoms'))})", ""))
    lines.append("Values:")
    disp = om.get("dispersionType") or ""
    for cl in om.get("classes", []) or []:
        head = f"  Row \"{cl.get('title')}\"" if cl.get("title") else "  Row (untitled)"
        if cl.get("denoms"):
            head += f" (row N: {_denoms_line(cl.get('denoms'))})"
        lines.append(head + ":")
        for ca in cl.get("categories", []) or []:
            ind = "    "
            if ca.get("title"):
                lines.append(f"    Category \"{ca.get('title')}\":")
                ind = "      "
            for ms in ca.get("measurements", []) or []:
                lines.append(_w(f"{ms.get('groupId')}: {_value(ms, disp)}", ind))
    ans = om.get("analyses") or []
    if ans:
        lines.append("Statistical analyses:")
        for k, an in enumerate(ans, start=1):
            s = (f"Analysis {k}: groups {', '.join(an.get('groupIds') or [])}; {an.get('paramType') or 'parameter not given'}"
                 f" {an.get('paramValue', '')}")
            if an.get("ciLowerLimit") is not None or an.get("ciUpperLimit") is not None:
                s += (f"; {an.get('ciPctValue', '?')}% {(an.get('ciNumSides') or 'sides not given').lower().replace('_', '-')}"
                      f" interval {an.get('ciLowerLimit', '-')} to {an.get('ciUpperLimit', '-')}")
            if an.get("dispersionType"):
                s += f"; dispersion {an.get('dispersionType')} {an.get('dispersionValue', '')}"
            for key, name in ANALYSIS_FIELDS:
                if an.get(key):
                    s += f"; {name}: {an[key]}"
            lines.append(_w(s, "  "))
    return "\n".join(lines)


def render(study, pid, items=None):
    ps = study["protocolSection"]
    enr = ps.get("designModule", {}).get("enrollmentInfo") or {}
    out = [f"Packet {pid}", "", f"Enrollment: {enr.get('count', 'not given')} participants ({enr.get('type', 'type not given')})"]
    if items is not None:
        out += ["", "Figures to judge"]
        for k, it in enumerate(items, start=1):
            out.append(_w(f"{k}. {it}", ""))
    for i, om in enumerate(outcome_measures(study), start=1):
        if SURV_TITLE.search(om.get("title") or ""):
            out += ["", "-" * 100, render_measure(i, om)]
    return "\n".join(out) + "\n"


def describe_cells(study, measure, cells):
    """Human-readable text of the cells of one flag (format of rules._cell, joined by ' ; ')."""
    oms = outcome_measures(study)
    parts = []
    for cell in cells.split(" ; "):
        f = cell.split("|")
        om = int(f[0][2:])
        gtitle = {g["id"]: g.get("title") for g in oms[om - 1].get("groups", [])}
        if len(f) == 3 and f[1] == "text":
            parts.append(f"outcome measure {om}, text \"{f[2]}\"")
            continue
        grp, label, val, n = f[1], "|".join(f[2:-2]), f[-2], f[-1]
        val = val.replace(", ", " to ")
        if "," in grp:
            parts.append(f"outcome measure {om}, statistical analysis {label.replace('analysis ', '')} (groups "
                         f"{grp.replace(',', ', ')}): estimate {val}")
        elif not grp and not label:
            parts.append(f"outcome measure {om}, statistical analysis (hazard ratio): estimate {val}")
        else:
            row = f"row \"{label}\"" if label else "untitled row"
            nn = n.replace("N=", "")
            parts.append(f"outcome measure {om}, group {grp} (\"{gtitle.get(grp, '')}\"), {row}: {val}"
                         + (f"; printed N {nn}" if nn not in ("None", "") else ""))
    return "; and ".join(parts)


# ------------------------------------------------------------------------------------------------ helpers
class Ids:
    def __init__(self, seed, taken=()):
        self.rng = np.random.default_rng(seed)
        self.taken = set(taken)

    def new(self):
        while True:
            pid = "".join(self.rng.choice(ALPHABET, 6))
            if pid not in self.taken:
                self.taken.add(pid)
                return pid


def batches(pids, sizes, seed, prefix, n_batches):
    """Shuffle, then fill n_batches by size (fewest bytes first), at most MAX_BATCH packets each."""
    order = list(np.random.default_rng(seed).permutation(sorted(pids)))
    load = [[0, i, []] for i in range(n_batches)]
    for p in order:
        cand = [b for b in load if len(b[2]) < MAX_BATCH]
        if not cand:
            raise SystemExit(f"{prefix}: more than {MAX_BATCH * n_batches} packets for {n_batches} batches")
        b = min(cand, key=lambda x: (x[0], x[1]))
        b[0] += sizes[p]
        b[2].append(p)
    return [(f"{prefix}_{b[1] + 1:02d}", b[2]) for b in load if b[2]]


def write_tsv(path, rows, cols):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def studies(ncts):
    want, got = set(ncts), {}
    for fr in ("primary", "secondary"):
        for st in iter_frame(fr):
            n = st["protocolSection"]["identificationModule"]["nctId"]
            if n in want:
                got[n] = st
    missing = want - set(got)
    if missing:
        raise SystemExit(f"{len(missing)} records not found in the frames, e.g. {sorted(missing)[:3]}")
    return got


def fresh(sub):
    d = PK / sub
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    return d


def taken_ids(names):
    taken = set()
    for name in names:
        if (KEYS / name).exists():
            taken |= {r["packet"] for r in read_tsv(KEYS / name)}
    return taken


# ------------------------------------------------------------------------------------------------ modes
def build():
    flags = [f for f in read_tsv(RES / "all" / "flags.tsv") if f["split"] == "validation"]
    recs = [r for r in read_tsv(RES / "all" / "records.tsv") if r["split"] == "validation"]
    if not flags:
        raise SystemExit("no validation flags")
    by_rec = {}
    for f in flags:
        by_rec.setdefault((f["frame"], f["nct"]), []).append(f)
    # open reading: unflagged draws per frame and hidden positives
    open_rows = []
    for fr, n in N_OPEN.items():
        pool = sorted(r["nct"] for r in recs if r["frame"] == fr and r["screenable"] == "1" and not r["rules"])
        rng = np.random.default_rng([SEEDS["open_draw"], list(N_OPEN).index(fr)])
        for nct in rng.choice(pool, n, replace=False):
            open_rows.append(dict(nct=str(nct), frame=fr, kind="unflagged", pool=len(pool)))
    err = sorted((r["frame"], r["nct"]) for r in recs if r["impossible"] == "1" or r["inconsistent"] == "1")
    pick = np.random.default_rng(SEEDS["hidden"]).choice(len(err), N_HIDDEN, replace=False)
    for k in sorted(pick):
        open_rows.append(dict(nct=err[k][1], frame=err[k][0], kind="hidden", pool=len(err)))
    st = studies({n for _, n in by_rec} | {r["nct"] for r in open_rows})
    ids = Ids(SEEDS["ids"])
    # flagged packets
    out = fresh("flagged")
    fp_rows, item_rows, sizes = [], [], {}
    for (fr, nct) in sorted(by_rec):
        pid = ids.new()
        fl = sorted(by_rec[(fr, nct)], key=lambda f: (int(f["measure"]), f["cells"], f["rule"]))
        items = [describe_cells(st[nct], int(f["measure"]), f["cells"]) for f in fl]
        txt = render(st[nct], pid, items)
        (out / f"{pid}.md").write_text(txt)
        sizes[pid] = len(txt)
        fp_rows.append(dict(packet=pid, nct=nct, frame=fr, items=len(items), bytes=len(txt)))
        for k, f in enumerate(fl, start=1):
            item_rows.append(dict(packet=pid, item=k, nct=nct, frame=fr, rule=f["rule"], tier=f["tier"],
                                  reason=f["reason"], measure=f["measure"], cells=f["cells"], text=items[k - 1]))
    # open packets
    out = fresh("open")
    op_rows = []
    order = np.random.default_rng(SEEDS["b4"]).permutation(len(open_rows))
    for k in order:
        r = open_rows[k]
        pid = ids.new()
        txt = render(st[r["nct"]], pid)
        (out / f"{pid}.md").write_text(txt)
        sizes[pid] = len(txt)
        op_rows.append(dict(packet=pid, **r, bytes=len(txt)))
    fl_ids = [r["packet"] for r in fp_rows]
    bt = batches(fl_ids, sizes, SEEDS["b3p1"], "b3p1", 7) + batches(fl_ids, sizes, SEEDS["b3p2"], "b3p2", 7) + \
        batches([r["packet"] for r in op_rows], sizes, SEEDS["b4"], "b4", 12)
    write_tsv(KEYS / "flagged_packets.tsv", fp_rows, ["packet", "nct", "frame", "items", "bytes"])
    write_tsv(KEYS / "flagged_items.tsv", item_rows,
              ["packet", "item", "nct", "frame", "rule", "tier", "reason", "measure", "cells", "text"])
    write_tsv(KEYS / "open_packets.tsv", op_rows, ["packet", "nct", "frame", "kind", "pool", "bytes"])
    write_tsv(KEYS / "batches.tsv", [dict(batch=b, n=len(p), bytes=sum(sizes[x] for x in p), packets=" ".join(p))
                                     for b, p in bt], ["batch", "n", "bytes", "packets"])
    print(json.dumps(dict(flagged_packets=len(fp_rows), flagged_items=len(item_rows), open_packets=len(op_rows),
                          open_by_kind={k: sum(r["kind"] == k for r in op_rows) for k in ("unflagged", "hidden")},
                          open_pools={r["frame"] + "_" + r["kind"]: r["pool"] for r in op_rows},
                          batches={b: len(p) for b, p in bt})))


def third():
    p1 = {(r["packet"], r["item"]): r for r in read_tsv(READS / "b3_pass1.tsv")}
    p2 = {(r["packet"], r["item"]): r for r in read_tsv(READS / "b3_pass2.tsv")}
    items = read_tsv(KEYS / "flagged_items.tsv")
    keys = {(r["packet"], r["item"]) for r in items}
    for name, d in (("pass 1", p1), ("pass 2", p2)):
        if set(d) != keys:
            raise SystemExit(f"{name}: {len(keys - set(d))} items missing, {len(set(d) - keys)} unknown")
    disputed = [r for r in items if p1[(r["packet"], r["item"])]["category"] != p2[(r["packet"], r["item"])]["category"]]
    pk = {r["packet"]: r for r in read_tsv(KEYS / "flagged_packets.tsv")}
    st = studies({r["nct"] for r in disputed})
    ids = Ids(SEEDS["later"], taken_ids(["flagged_packets.tsv", "open_packets.tsv"]))
    out = fresh("third")
    rows, irows, sizes = [], [], {}
    by_packet = {}
    for r in disputed:
        by_packet.setdefault(r["packet"], []).append(r)
    for src in sorted(by_packet):
        pid = ids.new()
        its = by_packet[src]
        txt = render(st[pk[src]["nct"]], pid, [r["text"] for r in its])
        (out / f"{pid}.md").write_text(txt)
        sizes[pid] = len(txt)
        rows.append(dict(packet=pid, source_packet=src, nct=pk[src]["nct"], items=len(its), bytes=len(txt)))
        for k, r in enumerate(its, start=1):
            irows.append(dict(packet=pid, item=k, source_packet=src, source_item=r["item"]))
    nb = max(1, -(-len(rows) // MAX_BATCH))
    bt = batches([r["packet"] for r in rows], sizes, SEEDS["later"], "b3third", nb) if rows else []
    write_tsv(KEYS / "third_packets.tsv", rows, ["packet", "source_packet", "nct", "items", "bytes"])
    write_tsv(KEYS / "third_items.tsv", irows, ["packet", "item", "source_packet", "source_item"])
    write_tsv(KEYS / "third_batches.tsv", [dict(batch=b, n=len(p), packets=" ".join(p)) for b, p in bt],
              ["batch", "n", "packets"])
    print(json.dumps(dict(disputed_items=len(disputed), third_packets=len(rows), batches={b: len(p) for b, p in bt})))


def confirm():
    first = read_tsv(READS / "b4_first.tsv")
    op = {r["packet"]: r for r in read_tsv(KEYS / "open_packets.tsv")}
    if {r["packet"] for r in first} != set(op):
        raise SystemExit("the open-reading calls do not cover exactly the open packets")
    figs = [r for r in first if r["figure"] != "0"]
    st = studies({op[r["packet"]]["nct"] for r in figs})
    ids = Ids(SEEDS["later"] + 1, taken_ids(["flagged_packets.tsv", "open_packets.tsv", "third_packets.tsv"]))
    out = fresh("confirm")
    rows, irows, sizes = [], [], {}
    by_packet = {}
    for r in figs:
        by_packet.setdefault(r["packet"], []).append(r)
    for src in sorted(by_packet):
        pid = ids.new()
        its = by_packet[src]
        texts = [f"outcome measure {r['om']}, group {r['group'] or '(not given)'}, row \"{r['row']}\": {r['value']}"
                 for r in its]
        txt = render(st[op[src]["nct"]], pid, texts)
        (out / f"{pid}.md").write_text(txt)
        sizes[pid] = len(txt)
        rows.append(dict(packet=pid, source_packet=src, nct=op[src]["nct"], items=len(its), bytes=len(txt)))
        for k, r in enumerate(its, start=1):
            irows.append(dict(packet=pid, item=k, source_packet=src, source_figure=r["figure"]))
    nb = max(1, -(-len(rows) // MAX_BATCH))
    bt = batches([r["packet"] for r in rows], sizes, SEEDS["later"] + 1, "b4confirm", nb) if rows else []
    write_tsv(KEYS / "confirm_packets.tsv", rows, ["packet", "source_packet", "nct", "items", "bytes"])
    write_tsv(KEYS / "confirm_items.tsv", irows, ["packet", "item", "source_packet", "source_figure"])
    write_tsv(KEYS / "confirm_batches.tsv", [dict(batch=b, n=len(p), packets=" ".join(p)) for b, p in bt],
              ["batch", "n", "packets"])
    print(json.dumps(dict(reported_figures=len(figs), confirm_packets=len(rows), batches={b: len(p) for b, p in bt})))


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    {"build": build, "third": third, "confirm": confirm}.get(mode, lambda: sys.exit(__doc__))()
