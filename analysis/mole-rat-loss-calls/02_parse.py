"""Parse the miniprot alignments into per-gene, per-assembly calls.

A query is intact in an assembly when its best-scoring alignment covers at least 90% of the protein with no frameshift
and no in-frame stop. miniprot marks splice sites that are not GT-AG (Donor=/Acceptor= attributes); GC donors are a
common canonical variant and are not counted as non-canonical here.

Writes results/
  alignments.tsv        every alignment (query, assembly, locus, score, coverage, identity, frameshifts, stops, splice tags)
  claims_status.tsv     best alignment of each human claim query in each assembly, with the paralog-locus check
  controls_status.tsv   best alignment of each control protein in each assembly
  mouse_status.tsv      best alignment of each mouse query in each assembly
  secondary_hits.tsv    further copies with frameshifts or stops of the eight genes (2011 and 2025 assemblies)
  calibration.tsv       per assembly: share of controls intact, identity floor, controls with a non-canonical donor
  claim_summary.tsv     one row per claim gene with its class across the four assemblies
"""
import re

import numpy as np
import pandas as pd

from common import ASM, CLAIM_GENES, CLAIMS, EIGHT, LONG_READ, MIN_COV, PARALOGS, RES, WORK


def parse(path, asm):
    rows, cur = [], None
    for line in open(path):
        if line.startswith("##PAF"):
            f = line.rstrip("\n").split("\t")
            tags = {t.split(":", 2)[0]: t.split(":", 2)[2] for t in f[13:] if t.count(":") >= 2}
            cur = dict(asm=asm, query=f[1], qlen=int(f[2]), qs=int(f[3]), qe=int(f[4]), strand=f[5], contig=f[6],
                       start=int(f[8]), end=int(f[9]), AS=int(tags["AS"]), fs=int(tags.get("fs", 0)),
                       st=int(tags.get("st", 0)), identity=np.nan, n_cds=0, donors=[], acceptors=[])
            rows.append(cur)
        elif cur is not None and "\tmRNA\t" in line:
            m = re.search(r"Identity=([\d.]+)", line)
            cur["identity"] = float(m.group(1)) if m else np.nan
        elif cur is not None and "\tCDS\t" in line:
            cur["n_cds"] += 1
            m = re.search(r"Donor=(\w+)", line)
            if m:
                cur["donors"].append(f"cds{cur['n_cds']}:{m.group(1)}")
            m = re.search(r"Acceptor=(\w+)", line)
            if m:
                cur["acceptors"].append(f"cds{cur['n_cds']}:{m.group(1)}")
    d = pd.DataFrame(rows)
    if d.empty:
        raise SystemExit(f"no alignments parsed from {path}")
    d["cov"] = (d.qe - d.qs) / d.qlen
    d["nc_donor"] = d.donors.map(lambda x: ";".join(s for s in x if not s.endswith(":GC")))
    d["gc_donor"] = d.donors.map(lambda x: ";".join(s for s in x if s.endswith(":GC")))
    d["nc_acceptor"] = d.acceptors.map(";".join)
    d = d.drop(columns=["donors", "acceptors"])
    d["intact"] = (d["cov"] >= MIN_COV) & (d.fs == 0) & (d.st == 0)
    return d


A = pd.concat([parse(WORK / f"{a}.gff", a) for a in ASM], ignore_index=True)
A = A.sort_values(["query", "asm", "AS", "contig", "start"], ascending=[True, True, False, True, True]).reset_index(drop=True)
A["rank"] = A.groupby(["query", "asm"]).cumcount() + 1
A["locus"] = A.contig + ":" + A.start.astype(str) + "-" + A.end.astype(str) + A.strand
cols = ["query", "asm", "rank", "locus", "AS", "qlen", "cov", "identity", "fs", "st", "n_cds", "nc_donor", "gc_donor",
        "nc_acceptor", "intact"]
A[cols].round({"cov": 4}).to_csv(RES / "alignments.tsv", sep="\t", index=False)
best = A[A["rank"] == 1].set_index(["query", "asm"])


def status(r):
    if r is None:
        return "no_hit"
    if r.intact:
        return "intact"
    if r.fs > 0 or r.st > 0:
        return "lesion"
    return "partial"


def best_row(q, a):
    return best.loc[(q, a)] if (q, a) in best.index else None


# calibration on the random control proteins
roles = pd.read_csv(RES / "query_roles.tsv", sep="\t")
ctrl = roles[roles.role == "control"]["query"].tolist()
crow, cal = [], []
for a in ASM:
    for q in ctrl:
        r = best_row(q, a)
        crow.append(dict(query=q, asm=a, status=status(r), cov=None if r is None else round(r["cov"], 4),
                         identity=None if r is None else r.identity, fs=None if r is None else r.fs,
                         st=None if r is None else r.st, nc_donor="" if r is None else r.nc_donor))
C = pd.DataFrame(crow)
C.to_csv(RES / "controls_status.tsv", sep="\t", index=False)
for a in ASM:
    c = C[C.asm == a]
    ok = c[c.status == "intact"]
    al = c[c.status != "no_hit"]
    cal.append(dict(asm=a, n_controls=len(c), n_aligned=len(al), n_intact=len(ok),
                    frac_intact_of_aligned=len(ok) / len(al), identity_floor=float(ok.identity.quantile(0.05)),
                    n_aligned_nc_donor=int((al.nc_donor != "").sum()), n_intact_nc_donor=int((ok.nc_donor != "").sum())))
CAL = pd.DataFrame(cal)
CAL.to_csv(RES / "calibration.tsv", sep="\t", index=False)
floor = dict(zip(CAL.asm, CAL.identity_floor))
print(CAL.to_string())

# claim genes
cls_of = {g: k for k, v in CLAIMS.items() for g in v}
tested = roles[(roles.role == "claim") & (roles.length > 0)].symbol.tolist()
out = []
for g in CLAIM_GENES:
    for a in ASM:
        if g not in tested:
            out.append(dict(gene=g, list=cls_of[g], asm=a, status="not_tested"))
            continue
        r = best_row(f"HS_{g}", a)
        rec = dict(gene=g, list=cls_of[g], asm=a, status=status(r))
        if r is not None:
            rec.update(locus=r.locus, AS=int(r.AS), cov=round(r["cov"], 4), identity=r.identity, fs=int(r.fs),
                       st=int(r.st), nc_donor=r.nc_donor, nc_acceptor=r.nc_acceptor,
                       below_identity_floor=bool(r.identity < floor[a]))
            if g in PARALOGS:
                # which of the gene and its paralogs scores best at this locus?
                comp = [f"HS_{g}"] + [f"PAR_{p}" for p in PARALOGS[g]]
                o = A[(A["query"].isin(comp)) & (A.asm == a) & (A.contig == r.contig) & (A.start < r.end) & (A.end > r.start)]
                rec["top_query_at_locus"] = o.sort_values(["AS", "query"], ascending=[False, True]).iloc[0]["query"]
        out.append(rec)
S = pd.DataFrame(out)
S.to_csv(RES / "claims_status.tsv", sep="\t", index=False)

# mouse queries
M = []
for g in EIGHT:
    for a in ASM:
        r = best_row(f"MM_{g}", a)
        M.append(dict(gene=g, asm=a, status=status(r), cov=None if r is None else round(r["cov"], 4),
                      identity=None if r is None else r.identity, fs=None if r is None else r.fs,
                      st=None if r is None else r.st, nc_donor="" if r is None else r.nc_donor))
pd.DataFrame(M).to_csv(RES / "mouse_status.tsv", sep="\t", index=False)

# secondary copies with lesions
sec = []
for a in ["hetgla1", "lr2025"]:
    d = parse(WORK / f"sec_{a}.gff", a)
    d = d.sort_values(["query", "AS", "contig", "start"], ascending=[True, False, True, True])
    d["rank"] = d.groupby("query").cumcount() + 1
    for _, h in d[(d["rank"] > 1) & ((d.fs > 0) | (d.st > 0))].iterrows():
        sec.append(dict(gene=h["query"][3:], asm=a, rank=int(h["rank"]), locus=f"{h.contig}:{h.start}-{h.end}{h.strand}",
                        AS=int(h.AS), best_AS=int(d[(d["query"] == h["query"]) & (d["rank"] == 1)].AS.iloc[0]),
                        cov=round(h["cov"], 4), identity=h.identity, fs=int(h.fs), st=int(h.st), n_cds=int(h.n_cds)))
pd.DataFrame(sec, columns=["gene", "asm", "rank", "locus", "AS", "best_AS", "cov", "identity", "fs", "st", "n_cds"]) \
    .to_csv(RES / "secondary_hits.tsv", sep="\t", index=False)

# one class per claim gene
summ = []
for g in CLAIM_GENES:
    s = S[S.gene == g].set_index("asm")
    st = s.status.to_dict()
    if all(v == "not_tested" for v in st.values()):
        k = "not_tested"
    else:
        good = {a: st[a] == "intact" and not s.loc[a, "below_identity_floor"] for a in ASM}
        if not any(good.values()):
            k = "no_intact_ortholog"
        elif g in EIGHT and all(s.loc[a, "nc_donor"] != "" for a in ASM if st[a] != "no_hit"):
            k = "intact_frame_noncanonical_donor"
        elif g in EIGHT and all(good.values()):
            k = "intact_all_four"
        elif g in EIGHT and all(good[a] for a in ASM if a != "hetgla1") and not good["hetgla1"]:
            k = "lesion_in_2011_assembly_only"
        else:
            k = "not_resolved"
    summ.append(dict(gene=g, list=cls_of[g], cls=k, **{f"status_{a}": st[a] for a in ASM}))
SUM = pd.DataFrame(summ)
SUM.to_csv(RES / "claim_summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(SUM.to_string())
print(SUM.cls.value_counts().to_string())
