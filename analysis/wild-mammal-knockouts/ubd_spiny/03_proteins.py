"""Protein-level searches: is there an intact FAT10 reading frame anywhere in each genome, and where is Gabbr1?

  - miniprot (frameshift- and stop-aware protein-to-genome alignment) of mouse and human FAT10 and mouse Gabbr1;
  - tblastn of mouse and human FAT10 against the whole genome (any FAT10-like coding fragment);
  - NCBI RefSeq models named Ubd/UBD in the two annotated spiny-mouse assemblies, and their predicted proteins compared
    with mouse FAT10 and with human ubiquitin-S27a (RPS27A) by blastp.

An intact copy is a single-frame, stop-free alignment covering at least 80% of mouse or human FAT10 at 60% identity or
more (miniprot: no frameshift or in-frame stop; tblastn: one hit, no stop in the aligned sequence).

Inputs : DATA/wild-mammal-knockouts/ubd_spiny/search/<label>/{miniprot.out,tblastn.tsv}, results/locus_summary.tsv,
         dl/refseq/*.gff.gz, dl/refseq_protein/*.fasta, dl/uniprot/*.fasta
Outputs: results/protein_hits.tsv     best miniprot and tblastn FAT10 alignments per genome and query
         results/genome_status.tsv    one row per genome: intact call, best alignment, Gabbr1 versus Ubd locus
         results/refseq_models.tsv    RefSeq Ubd/UBD models and blastp identities of their proteins
"""
import gzip
import re
import subprocess
import tempfile
import urllib.parse

import pandas as pd

from common import DL, RES, SEARCH, assemblies, tool

MIN_COV, MIN_ID = 0.8, 0.6
REFSEQ = {"Aco_russatus": ("Aco_russatus.gff.gz", "XP_051004342.1"),
          "Aco_minous": ("Aco_minous.gff.gz", "XP_084610070.1")}


def parse_miniprot(fn):
    rows, cur = [], None
    for line in open(fn):
        if line.startswith("##PAF"):
            if cur is not None:
                rows.append(cur)
            p = line.rstrip("\n").split("\t")[1:]
            tags = dict(x.split(":", 2)[0::2] for x in p[12:])
            qs, qe, qlen = int(p[2]), int(p[3]), int(p[1])
            cur = dict(query=p[0], qlen=qlen, qstart=qs + 1, qend=qe, qcov=(qe - qs) / qlen, strand=p[4],
                       contig=p[5], tstart=int(p[7]) + 1, tend=int(p[8]), score=int(tags["AS"]),
                       n_fs=int(tags.get("fs", 0)), n_stop=int(tags.get("st", 0)), identity=None)
        elif "\tmRNA\t" in line and cur is not None and cur["identity"] is None:
            a = dict(kv.split("=", 1) for kv in line.rstrip("\n").split("\t")[8].split(";") if "=" in kv)
            if a.get("Target", "").split(" ")[0] != cur["query"]:
                raise RuntimeError(f"{fn}: mRNA line does not follow its PAF record ({cur['query']})")
            cur["identity"] = float(a["Identity"])
    if cur is not None:
        rows.append(cur)
    return pd.DataFrame(rows)


def parse_tblastn(fn):
    cols = "q s pid length qs qe ss se ev bit frame qlen sseq stitle".split()
    t = pd.read_csv(fn, sep="\t", header=None, names=cols)
    if t.empty:
        return t
    t["contig"] = t["stitle"].str.split().str[0]
    t["gpos"] = t[["ss", "se"]].min(axis=1)
    t["hsp_cov"] = (t["qe"] - t["qs"] + 1) / t["qlen"]
    t["stops"] = t["sseq"].str.count(r"\*")
    return t


def tblastn_loci(t):
    """Group hits of one query into loci (same sequence, within 20 kb); summarize each locus."""
    out = []
    for (q, c), g in t.sort_values(["q", "contig", "gpos"]).groupby(["q", "contig"], sort=True):
        locs = []
        for r in g.itertuples():
            if locs and r.gpos - locs[-1]["end"] < 20000:
                locs[-1]["rows"].append(r)
                locs[-1]["end"] = max(locs[-1]["end"], r.gpos)
            else:
                locs.append(dict(start=r.gpos, end=r.gpos, rows=[r]))
        for L in locs:
            cov = set()
            for r in L["rows"]:
                cov.update(range(r.qs, r.qe + 1))
            best = max(L["rows"], key=lambda r: r.bit)
            out.append(dict(query=q, contig=c, start=int(L["start"]), n_hsp=len(L["rows"]),
                            frames=",".join(sorted({str(r.frame) for r in L["rows"]})),
                            qcov=round(len(cov) / best.qlen, 3), best_pid=best.pid, best_bit=best.bit,
                            best_hsp_cov=round(best.hsp_cov, 3), stops=int(sum(r.stops for r in L["rows"]))))
    return pd.DataFrame(out)


def blastp(query_seq, subject_fa):
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as f:
        f.write(f">q\n{query_seq}\n")
        qn = f.name
    out = subprocess.run([tool("blastp"), "-query", qn, "-subject", str(subject_fa), "-evalue", "10",
                          "-outfmt", "6 pident length qstart qend sstart send bitscore"],
                         capture_output=True, text=True, check=True).stdout.splitlines()
    if not out:
        return None
    pid, ln, qs, qe, ss, se, bit = out[0].split("\t")
    return dict(pid=float(pid), length=int(ln), bit=float(bit))


def fasta_seq(fn):
    return "".join(x.strip() for x in open(fn) if not x.startswith(">"))


def main():
    RES.mkdir(exist_ok=True)
    loc = pd.read_csv(RES / "locus_summary.tsv", sep="\t").set_index("genome")
    hit_rows, status = [], []
    for a in assemblies():
        lab = a["label"]
        mp = parse_miniprot(SEARCH / lab / "miniprot.out")
        if mp.empty:   # possible when FAT10 is gone and Gabbr1 is not resolved; say so rather than fail
            print(f"WARNING {lab}: no miniprot alignment for any query (FAT10 or Gabbr1)")
            mp = pd.DataFrame(columns=["query", "qlen", "qstart", "qend", "qcov", "strand", "contig", "tstart",
                                       "tend", "score", "n_fs", "n_stop", "identity"])
        tb = parse_tblastn(SEARCH / lab / "tblastn.tsv")
        L = loc.loc[lab]
        at_locus = lambda c, s, e: (c == L["contig"]) & (e >= L["locus_start"] - 5000) & (s <= L["locus_end"] + 5000)  # noqa: E731
        row = dict(genome=lab, species=a["species"], group=a["group"])
        intact = False
        for q in ["m_Ubd", "h_UBD"]:
            m = mp[mp["query"] == q].sort_values("score", ascending=False)
            if m.empty:
                hit_rows.append(dict(genome=lab, method="miniprot", query=q, found=False))
            else:
                b = m.iloc[0]
                ok = (b.qcov >= MIN_COV) and (b.identity >= MIN_ID) and b.n_fs == 0 and b.n_stop == 0
                full = m[(m.qcov >= MIN_COV) & (m.identity >= MIN_ID) & (m.n_fs == 0) & (m.n_stop == 0)]
                intact |= not full.empty
                hit_rows.append(dict(genome=lab, method="miniprot", query=q, found=True, contig=b.contig,
                                     start=int(b.tstart), end=int(b.tend), qcov=round(b.qcov, 3),
                                     identity=b.identity, frameshifts=int(b.n_fs), stops=int(b.n_stop),
                                     at_ubd_locus=bool(at_locus(b.contig, b.tstart, b.tend)), intact=bool(ok)))
                row[f"{q}_mp_identity"] = b.identity
                row[f"{q}_mp_qcov"] = round(b.qcov, 3)
                row[f"{q}_mp_fs"] = int(b.n_fs)
                row[f"{q}_mp_stops"] = int(b.n_stop)
                row[f"{q}_mp_at_locus"] = bool(at_locus(b.contig, b.tstart, b.tend))
            if tb.empty or tb[tb["q"].str.endswith(q)].empty:
                hit_rows.append(dict(genome=lab, method="tblastn", query=q, found=False))
                continue
            tq = tb[tb["q"].str.endswith(q)]
            single = tq[(tq.hsp_cov >= MIN_COV) & (tq.pid >= 100 * MIN_ID) & (tq.stops == 0)]
            intact |= not single.empty
            tl = tblastn_loci(tq).sort_values("best_bit", ascending=False)
            b = tl.iloc[0]
            hit_rows.append(dict(genome=lab, method="tblastn", query=q, found=True, contig=b.contig, start=int(b.start),
                                 qcov=b.qcov, identity=round(b.best_pid / 100, 4), stops=int(b.stops),
                                 frames=b.frames, n_hsp=int(b.n_hsp),
                                 at_ubd_locus=bool(at_locus(b.contig, b.start, b.start)),
                                 intact=bool(not single.empty)))
            row[f"{q}_tb_best_pid"] = b.best_pid
            row[f"{q}_tb_qcov"] = b.qcov
            row[f"{q}_tb_at_locus"] = bool(at_locus(b.contig, b.start, b.start))
        row["intact"] = intact
        g = mp[mp["query"] == "m_Gabbr1"].sort_values("score", ascending=False)
        if g.empty:
            row.update(gabbr1_contig="", gabbr1_same_sequence=False)
        else:
            gb = g.iloc[0]
            same = gb.contig == L["contig"]
            dist = (max(gb.tstart, L["locus_start"]) - min(gb.tend, L["locus_end"])) if same else None
            row.update(gabbr1_contig=gb.contig, gabbr1_start=int(gb.tstart), gabbr1_qcov=round(gb.qcov, 3),
                       gabbr1_same_sequence=bool(same), gabbr1_ubd_distance=dist)
        row.update(ubd_locus=f"{L['contig']}:{int(L['locus_start'])}-{int(L['locus_end'])}")
        status.append(row)
    pd.DataFrame(hit_rows).to_csv(RES / "protein_hits.tsv", sep="\t", index=False)
    st = pd.DataFrame(status)
    st.to_csv(RES / "genome_status.tsv", sep="\t", index=False)

    # RefSeq models named Ubd/UBD
    mouse = fasta_seq(DL / "uniprot" / "P63072.fasta")
    rows = []
    for lab, (gff, prot) in REFSEQ.items():
        cds = []
        note = ""
        with gzip.open(DL / "refseq" / gff, "rt") as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) == 9 and p[2] == "CDS" and f"Name={prot};" in p[8]:
                    cds.append((p[0], int(p[3]), int(p[4]), p[6]))
                    m = re.search(r"Note=([^;]+)", p[8])
                    note = urllib.parse.unquote(m.group(1)) if m else ""
        if not cds:
            raise RuntimeError(f"{prot} not found in {gff}")
        pf = DL / "refseq_protein" / f"{prot}.fasta"
        seq = fasta_seq(pf)
        r = dict(genome=lab, protein=prot, contig=cds[0][0], start=min(c[1] for c in cds), end=max(c[2] for c in cds),
                 n_cds=len(cds), length_aa=len(seq), note=note,
                 same_sequence_as_ubd_locus=cds[0][0] == loc.loc[lab, "contig"])
        for name, fn in [("mouse_FAT10", DL / "uniprot" / "P63072.fasta"),
                         ("human_RPS27A", DL / "uniprot" / "P62979.fasta")]:
            h = blastp(seq, fn)
            r[f"{name}_pid"] = h["pid"] if h else None
            r[f"{name}_alnlen"] = h["length"] if h else 0
        rows.append(r)
    assert mouse
    pd.DataFrame(rows).to_csv(RES / "refseq_models.tsv", sep="\t", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 40):
        print(st.to_string(index=False))
        print(pd.DataFrame(rows).drop(columns="note").to_string(index=False))


if __name__ == "__main__":
    main()
