#!/usr/bin/env python3
"""Find the Olfml1 last-exon frameshift and classify it in 19 mouse genomes and rat.

1. Rebuild the GRCm39 (C57BL/6J) canonical coding sequence of Olfml1 (ENSMUST00000120990) from its Ensembl exons,
   translate it, and check it against the Ensembl protein (233 residues).
2. In every genome, find the three C57BL/6J coding exons (+/- 40 nt) by local alignment, join the aligned coding
   parts of exons 1 and 2 to the last exon read from its aligned acceptor to the first in-frame stop, and translate.
3. List the coding indels against C57BL/6J in each genome, and read the length of the T run at the frameshift site.
4. Compare the 129S1/SvImJ open reading frame with rat and human Olfml1 (UniProt Q66H86, Q6UWY5) and place the
   C57BL/6J truncation on the human olfactomedin-like domain (UniProt DOMAIN 140..397).

Writes results/olfml1.json, results/strain_calls.tsv, and results/proteins.fa.
"""
import json
import re
import sys
from pathlib import Path

from Bio import Align
from Bio.Align import substitution_matrices
from Bio.Seq import Seq

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
RES.mkdir(exist_ok=True)
ENS = DATA / "olfml1-b6-truncation" / "ensembl"
UNI = DATA / "olfml1-b6-truncation" / "uniprot"

GENOMES = {  # Ensembl species name -> (label, group)
    "mus_musculus": ("C57BL/6J", "classical"), "mus_musculus_c57bl6nj": ("C57BL/6NJ", "classical"),
    "mus_musculus_aj": ("A/J", "classical"), "mus_musculus_akrj": ("AKR/J", "classical"),
    "mus_musculus_balbcj": ("BALB/cJ", "classical"), "mus_musculus_fvbnj": ("FVB/NJ", "classical"),
    "mus_musculus_129s1svimj": ("129S1/SvImJ", "classical"), "mus_musculus_c3hhej": ("C3H/HeJ", "classical"),
    "mus_musculus_cbaj": ("CBA/J", "classical"), "mus_musculus_dba2j": ("DBA/2J", "classical"),
    "mus_musculus_lpj": ("LP/J", "classical"), "mus_musculus_nodshiltj": ("NOD/ShiLtJ", "classical"),
    "mus_musculus_nzohlltj": ("NZO/HlLtJ", "classical"), "mus_musculus_casteij": ("CAST/EiJ", "wild-derived"),
    "mus_musculus_pwkphj": ("PWK/PhJ", "wild-derived"), "mus_musculus_wsbeij": ("WSB/EiJ", "wild-derived"),
    "mus_spretus": ("M. spretus (SPRET/EiJ)", "other Mus"), "mus_caroli": ("M. caroli (CAROLI/EiJ)", "other Mus"),
    "mus_pahari": ("M. pahari (PAHARI/EiJ)", "other Mus"), "rattus_norvegicus": ("Rat", "rat"),
}
ENSEMBL_RELEASE = 116   # the Ensembl release named in the README and on the page
FL = 40          # genomic flank added to each C57BL/6J coding exon for the local alignment
TAIL = 1000      # last-exon sequence after the acceptor carried into the alignment (covers the 402-codon frame)


served = json.loads((ENS / "info_data.json").read_text())["releases"]
if served != [ENSEMBL_RELEASE]:
    raise SystemExit(f"Ensembl REST served release {served}; the cached records and the page assume {ENSEMBL_RELEASE}")


def region(g):
    """Gene region (+/- 3 kb) on the plus strand and its start coordinate."""
    lk = json.loads((ENS / f"olfml1_lk_{g}.json").read_text())
    sq = json.loads((ENS / f"olfml1_sq_{g}.json").read_text())
    _, asm, chrom, start, end, strand = sq["id"].split(":")
    if lk["strand"] != 1 or strand != "1":
        raise SystemExit(f"{g}: gene or region not on the plus strand; this script assumes the plus strand")
    return sq["seq"].upper(), asm, chrom, int(start)


def uniprot(acc):
    txt = (UNI / f"{acc}.txt").read_text()
    seq = re.sub(r"[\s\d/]", "", txt.split("\nSQ ")[1].split("\n", 1)[1])
    feats = {}
    for m in re.finditer(r"^FT   (\w+)\s+(\d+)\.\.(\d+)", txt, re.M):
        feats.setdefault(m.group(1), (int(m.group(2)), int(m.group(3))))
    return seq, feats


def translate_to_stop(nt):
    p = str(Seq(nt[: len(nt) // 3 * 3]).translate())
    return p.split("*")[0], "*" in p


nt_al = Align.PairwiseAligner(mode="local", match_score=2, mismatch_score=-3, open_gap_score=-5,
                              extend_gap_score=-2)
pr_al = Align.PairwiseAligner(mode="global", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                              open_gap_score=-11, extend_gap_score=-1)


def pmap(aln):
    """Map query index -> target index (None where the query base sits in a target gap)."""
    m = {}
    for (t0, t1), (q0, q1) in zip(*aln.aligned):
        for k in range(q1 - q0):
            m[q0 + k] = t0 + k
    return m


def indels(aln, lo, hi):
    """Gaps between aligned blocks whose query position lies in [lo, hi): (query pos, kind, length, bases)."""
    out = []
    (tb, qb) = aln.aligned
    for i in range(1, len(tb)):
        dt, dq = tb[i][0] - tb[i - 1][1], qb[i][0] - qb[i - 1][1]
        qpos = qb[i - 1][1]
        if not lo <= qpos < hi:
            continue
        if dt > 0 and dq == 0:
            out.append((qpos, "extra in genome", dt, aln.target[tb[i - 1][1]: tb[i][0]]))
        elif dq > 0 and dt == 0:
            out.append((qpos, "missing in genome", dq, aln.query[qb[i - 1][1]: qb[i][0]]))
        elif dq > 0 and dt > 0:
            out.append((qpos, "unaligned stretch", max(dt, dq), ""))
    return out


def identity(a, b):
    aln = pr_al.align(a, b)[0]
    same = sum(1 for (s0, s1), (t0, t1) in zip(*aln.aligned) for k in range(s1 - s0) if a[s0 + k] == b[t0 + k])
    return same, aln


# --- 1. C57BL/6J canonical coding sequence -------------------------------------------------------------------------
b6, b6_asm, b6_chr, b6_start = region("mus_musculus")
lx = json.loads((ENS / "lookupx_Olfml1.json").read_text())
canon = [t for t in lx["Transcript"] if t.get("is_canonical")][0]
tl = canon["Translation"]
exons = sorted(canon["Exon"], key=lambda e: e["start"])
blocks = [(max(e["start"], tl["start"]), min(e["end"], tl["end"])) for e in exons
          if e["end"] >= tl["start"] and e["start"] <= tl["end"]]
cds = "".join(b6[a - b6_start: b + 1 - b6_start] for a, b in blocks)
b6_prot = str(Seq(cds).translate()).rstrip("*")
ens_prot = json.loads((ENS / "prot_mouse_canonical.json").read_text())["seq"]
assert b6_prot == ens_prot, "rebuilt C57BL/6J protein differs from the Ensembl protein"
assert len(blocks) == 3 and blocks[-1][0] == exons[-1]["start"], "expected three coding exons, the last one spliced"
acceptor = blocks[-1][0]
other_models = sorted({(t["id"], t["biotype"], t["Translation"]["length"]) for t in lx["Transcript"]
                       if t.get("Translation")}, key=lambda x: -x[2])

# --- 2-3. every genome -----------------------------------------------------------------------------------------------
rows, seqs = [], {}
for g, (label, group) in GENOMES.items():
    s, asm, chrom, start = region(g)
    parts, evs, cpos = [], [], {}
    for k, (a, b) in enumerate(blocks):
        last = k == len(blocks) - 1
        q0, q1 = a - FL, (a + TAIL if last else b + FL + 1)
        q = b6[q0 - b6_start: q1 - b6_start]
        aln = nt_al.align(s, q)[0]
        m = pmap(aln)
        i0 = m.get(a - q0)
        if i0 is None:
            raise SystemExit(f"{label}: start of C57BL/6J coding exon {k + 1} falls in an alignment gap")
        if last:
            parts.append((i0, None))
            cpos["acceptor"] = start + i0
            hi = q1 - q0
        else:
            i1 = m.get(b - q0)
            if i1 is None:
                raise SystemExit(f"{label}: end of C57BL/6J coding exon {k + 1} falls in an alignment gap")
            parts.append((i0, i1))
            hi = b - q0 + 1
        evs += [(q0 + p, kind, n, bases, k + 1) for p, kind, n, bases in indels(aln, a - q0, hi)]
    nt = "".join(s[i0: i1 + 1] for i0, i1 in parts[:-1])
    n_up = len(nt)
    nt += s[parts[-1][0]:]
    prot, stopped = translate_to_stop(nt)
    if not stopped:
        raise SystemExit(f"{label}: no in-frame stop within the region")
    lastexon_cds = 3 * len(prot) - n_up     # last-exon coding length without the stop codon
    # keep only the last-exon indels that fall inside this genome's reading frame (C57BL/6J coordinates)
    evs = [e for e in evs if e[4] < 3 or e[0] < acceptor + lastexon_cds]
    # T run at the frameshift site: anchor on the 10 bases before it in C57BL/6J
    anchor = b6[107189602 - b6_start: 107189612 - b6_start]
    hits = [mm.start() for mm in re.finditer(anchor, s)]
    near = [h for h in hits if abs(h - (cpos["acceptor"] - start + 257)) < 200]
    trun = len(re.match(r"T*", s[near[0] + 10:]).group(0)) if len(near) == 1 else None
    seqs[label] = prot
    rows.append({"genome": g, "label": label, "group": group, "assembly": asm, "chrom": chrom,
                 "acceptor": cpos["acceptor"], "protein_len": len(prot), "t_run": trun,
                 "indels": [{"b6_pos": int(p), "kind": kind, "len": int(n), "bases": str(bases), "exon": ex}
                            for p, kind, n, bases, ex in evs]})

by = {r["label"]: r for r in rows}
# call the C57BL/6J extra T: no 1-nt gap against C57BL/6J inside the T run; the T-run length must agree where read
for r in rows:
    gap = [e for e in r["indels"] if e["len"] == 1 and e["kind"] == "missing in genome"
           and 107189612 <= e["b6_pos"] <= 107189612 + by["C57BL/6J"]["t_run"]]
    r["b6_frameshift"] = not gap
    if r["t_run"] is not None:
        assert r["b6_frameshift"] == (r["t_run"] == by["C57BL/6J"]["t_run"]), f"{r['label']}: T run and alignment disagree"
assert seqs["C57BL/6J"] == b6_prot, "C57BL/6J protein from the alignment path differs from the canonical protein"
s129 = seqs["129S1/SvImJ"]

# --- the C57BL/6J versus 129S1 frameshift ------------------------------------------------------------------------------
fs = [e for e in by["129S1/SvImJ"]["indels"]]
assert len(fs) == 1 and fs[0]["len"] == 1 and fs[0]["kind"] == "missing in genome", f"unexpected 129S1 indels: {fs}"
assert fs[0]["bases"] == "T", f"129S1 gap is not a T: {fs}"
# left-normalized start of the T run: walk left from the C57BL/6J base missing in 129S1 over the preceding T's;
# it must equal the coordinate used for the T-run anchor above
run_start = fs[0]["b6_pos"]
while b6[run_start - 1 - b6_start] == "T":
    run_start -= 1
assert run_start == 107189612, f"T run starts at {run_start}, not at the anchor coordinate 107189612"
run_end = run_start + by["C57BL/6J"]["t_run"] - 1
b6_cds_pos = sum(b - a + 1 for a, b in blocks[:-1]) + (run_start - acceptor) + 1   # left-normalized extra T
shared = next(i for i, (x, y) in enumerate(zip(b6_prot, s129)) if x != y)
novel = b6_prot[shared:]

# --- 4. rat, human, and the olfactomedin-like domain ------------------------------------------------------------------
rat, rat_f = uniprot("Q66H86")
hum, hum_f = uniprot("Q6UWY5")
q8b, q8b_f = uniprot("Q8BSH2")
rat_id, _ = identity(s129, rat)
hum_id, hum_aln = identity(s129, hum)
b6_rat_id, _ = identity(b6_prot[:shared], rat[:shared])
m2h = {}
for (s0, s1), (t0, t1) in zip(*hum_aln.aligned):
    for k in range(s1 - s0):
        m2h[s0 + k + 1] = t0 + k + 1
d0, d1 = hum_f["DOMAIN"]
last_shared_h = m2h[shared]
dom_len = d1 - d0 + 1
dom_kept = last_shared_h - d0 + 1
dom_lost = d1 - last_shared_h

out = {
    "ensembl_release": served[0], "assembly": b6_asm, "chrom": b6_chr,
    "b6_canonical": canon["id"], "b6_protein_len": len(b6_prot), "b6_protein_matches_ensembl": True,
    "b6_coding_blocks": blocks, "b6_coding_block_len": [b - a + 1 for a, b in blocks],
    "grcm39_coding_models": [{"id": i, "biotype": bt, "length": n} for i, bt, n in other_models],
    "grcm39_longest_model": other_models[0][2],
    "frameshift": {"b6_t_run": by["C57BL/6J"]["t_run"], "s129_t_run": by["129S1/SvImJ"]["t_run"],
                   "grcm39_run_start": run_start, "grcm39_run_end": run_end, "b6_cds_pos": b6_cds_pos,
                   "codon": (b6_cds_pos - 1) // 3 + 1, "exon": 3, "exon_is_last": True,
                   "context_b6": b6[run_start - 20 - b6_start: run_end + 21 - b6_start]},
    "s129_protein_len": len(s129), "s129_cds_len_with_stop": 3 * len(s129) + 3,
    "shared_residues": shared, "novel_residues": len(novel), "novel_tail": novel,
    "lost_residues_vs_129": len(s129) - shared,
    "rat_len": len(rat), "rat_identity_129": rat_id, "human_len": len(hum), "human_identity_129": hum_id,
    "b6_shared_rat_identity": b6_rat_id,
    "human_signal": hum_f["SIGNAL"], "human_domain": [d0, d1], "rat_domain": list(rat_f["DOMAIN"]),
    "domain_len": dom_len, "domain_kept": dom_kept, "domain_lost": dom_lost,
    "domain_lost_pct": round(100 * dom_lost / dom_len, 1), "last_shared_human_pos": last_shared_h,
    "uniprot_Q8BSH2_len": len(q8b), "uniprot_Q8BSH2_domain": list(q8b_f["DOMAIN"]),
    "uniprot_Q8BSH2_equals_b6": q8b == b6_prot, "rat_genome_equals_uniprot": seqs["Rat"] == rat,
    "rat_genome_identity_uniprot": identity(seqs["Rat"], rat)[0],
    "genomes_b6_frameshift": [r["label"] for r in rows if r["b6_frameshift"]],
    "genomes_intact": [r["label"] for r in rows if not r["b6_frameshift"]],
    "protein_len_by_genome": {r["label"]: r["protein_len"] for r in rows},
}
(RES / "olfml1.json").write_text(json.dumps(out, indent=1, default=int) + "\n")

with open(RES / "strain_calls.tsv", "w") as f:
    f.write("genome\tlabel\tgroup\tassembly\tchrom\tacceptor\tt_run\tb6_frameshift\tprotein_len\t"
            "identical_to_129S1\tother_coding_indels\n")
    for r in rows:
        p = seqs[r["label"]]
        ident = sum(1 for x, y in zip(p, s129) if x == y)
        fsb6 = r["b6_frameshift"]
        other = [f"exon{e['exon']}:{e['kind']}:{e['len']}@{e['b6_pos']}" for e in r["indels"]
                 if not (e["len"] == 1 and run_start <= e["b6_pos"] <= run_end + 1)]
        f.write(f"{r['genome']}\t{r['label']}\t{r['group']}\t{r['assembly']}\t{r['chrom']}\t{r['acceptor']}\t"
                f"{r['t_run']}\t{'yes' if fsb6 else 'no'}\t{r['protein_len']}\t{ident}\t{';'.join(other) or 'none'}\n")
with open(RES / "proteins.fa", "w") as f:
    for lab, p in seqs.items():
        f.write(f">{lab}\n{p}\n")
for r in rows:
    print(f"{r['label']:26s} T{r['t_run']}  {r['protein_len']:4d} aa  "
          f"{[(e['exon'], e['kind'], int(e['len']), int(e['b6_pos'])) for e in r['indels']]}")
print(json.dumps({k: v for k, v in out.items() if k not in ("grcm39_coding_models",)}, default=int)[:1500])
