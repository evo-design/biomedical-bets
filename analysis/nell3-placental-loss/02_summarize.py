"""Summarize the searches of step 01 into small result tables.

Outputs (results/):
  panel_hits.tsv      per proteome: best BLASTP hit of the opossum protein, its coverage and identity, and whether the
                      hit's own best match in the opossum proteome is the query protein (reciprocal best hit)
  pfam.tsv            Pfam domains of the opossum and Xenopus proteins
  nell.tsv            pairwise BLASTP of the opossum protein against human NELL1 and NELL2
  genomes.tsv         per genome: GAD2 and APBB1IP anchors, the opossum protein's best miniprot alignment in the
                      interval (coverage, identity, frameshifts, stops) and its tblastn hits there
  lesions.tsv         frameshift and stop positions (opossum protein coordinates) in each genome's interval alignment
  hsps.tsv            the non-redundant tblastn HSPs (E < 1e-5) of the opossum protein in each genome's interval
  external.json       the opossum query length and the Ensembl records read by 03_numbers.py (gene ENSG00000284951;
                      the human orthologue of zebrafish nell3 in Ensembl Compara)
"""
import json
import re

import pandas as pd

from common import D, DL, WORK, RES, OPOSSUM, opossum_len, table, read_fasta

COLS = ["qseqid", "sseqid", "pident", "length", "qlen", "slen", "qstart", "qend", "sstart", "send", "evalue", "bitscore"]


def opossum_gene_of():
    """Map opossum protein accession -> gene (LOC id or symbol) from the RefSeq FASTA headers."""
    out = {}
    import gzip
    with gzip.open(DL / "proteomes" / "Monodelphis_domestica.faa.gz", "rt") as f:
        for line in f:
            if line.startswith(">"):
                acc = line[1:].split()[0]
                m = re.search(r"(LOC\d+)", line)
                out[acc] = m.group(1) if m else line[1:].split(" ", 1)[1].strip()
    return out


def panel():
    q = pd.read_csv(WORK / "queries_vs_panel.tsv", sep="\t", names=COLS)
    q = q[q["qseqid"] == "opossum"].copy()
    q["proteome"] = q["sseqid"].str.split("|").str[0]
    q["acc"] = q["sseqid"].str.split("|").str[1]
    back = pd.read_csv(WORK / "besthits_vs_opossum.tsv", sep="\t", names=COLS)
    back = back.sort_values(["qseqid", "bitscore"], ascending=[True, False]).drop_duplicates("qseqid")
    gene = opossum_gene_of()
    target_gene = gene[OPOSSUM]
    rows = []
    for p in table("proteomes.tsv"):
        s = q[q["proteome"] == p["label"]].sort_values("bitscore", ascending=False)
        if s.empty:
            rows.append(dict(proteome=p["label"], clade=p["clade"], n_hits=0))
            continue
        b = s.iloc[0]
        hsps = s[s["sseqid"] == b["sseqid"]]
        covered = set()
        for h in hsps.itertuples():
            covered.update(range(h.qstart, h.qend + 1))
        r = back[back["qseqid"] == b["sseqid"]]
        rb = r.iloc[0]["sseqid"] if not r.empty else ""
        rows.append(dict(proteome=p["label"], clade=p["clade"], n_hits=s["sseqid"].nunique(), best=b["acc"],
                         pident=b["pident"], qcov=round(len(covered) / b["qlen"], 4), slen=int(b["slen"]),
                         evalue=b["evalue"], bitscore=b["bitscore"], reciprocal_hit=rb,
                         reciprocal=bool(rb) and gene.get(rb, "") == target_gene))
    df = pd.DataFrame(rows)
    df.to_csv(RES / "panel_hits.tsv", sep="\t", index=False)
    return df


def pfam():
    rows = []
    for line in open(WORK / "pfam_domtbl.txt"):
        if line.startswith("#"):
            continue
        p = line.split()
        rows.append(dict(query=p[3], domain=p[0], pfam=p[1], i_evalue=float(p[12]), env_from=int(p[19]),
                         env_to=int(p[20])))
    df = pd.DataFrame(rows).sort_values(["query", "env_from"])
    df.to_csv(RES / "pfam.tsv", sep="\t", index=False)
    return df


def nell():
    df = pd.read_csv(WORK / "opossum_vs_nell12.tsv", sep="\t", names=COLS)
    out = []
    for s in ["human_NELL1", "human_NELL2"]:
        x = df[df["sseqid"] == s]
        out.append(dict(subject=s, n_hsps=len(x), best_evalue=x["evalue"].min() if len(x) else None,
                        best_bits=x["bitscore"].max() if len(x) else None))
    o = pd.DataFrame(out)
    o.to_csv(RES / "nell.tsv", sep="\t", index=False)
    return o


def parse_miniprot(fn):
    rows, cur = [], None
    for line in open(fn):
        if line.startswith("##PAF"):
            if cur is not None:
                rows.append(cur)
            p = line.rstrip("\n").split("\t")[1:]
            tags = {x.split(":", 2)[0]: x.split(":", 2)[2] for x in p[12:]}
            qs, qe, ql = int(p[2]), int(p[3]), int(p[1])
            q = qs + 1
            fs = []
            for n, op in re.findall(r"(\d+)([MIDFGNUV])", tags["cg"]):
                n = int(n)
                if op in "MI":
                    q += n
                elif op in "UV":                 # phase-1 and phase-2 introns consume the split codon's residue
                    q += 1
                elif op == "G":
                    fs.append(q)
                    q += 1
                elif op == "F":
                    fs.append(q)
            cur = dict(query=p[0], qlen=ql, qstart=qs + 1, qend=qe, qcov=(qe - qs) / ql, contig=p[5],
                       tstart=int(p[7]) + 1, tend=int(p[8]), score=int(tags["AS"]), n_fs=int(tags.get("fs", 0)),
                       n_stop=int(tags.get("st", 0)), fs_pos=fs, stop_pos=[], ata="", aqa="", identity=None)
        elif line.startswith("##ATA") and cur is not None:
            cur["ata"] = line.rstrip("\n").split("\t", 1)[1]
        elif line.startswith("##AQA") and cur is not None:
            cur["aqa"] = line.rstrip("\n").split("\t", 1)[1]
        elif "\tmRNA\t" in line and cur is not None and cur["identity"] is None:
            cur["identity"] = float(re.search(r"Identity=([0-9.]+)", line).group(1))
    if cur is not None:
        rows.append(cur)
    for r in rows:
        q = r["qstart"] - 1
        for a, b in zip(r.pop("ata"), r.pop("aqa")):
            if b.isalpha():
                q += 1
            if a == "*":
                pos = q if b.isalpha() else q + 1
                if pos <= r["qend"]:
                    r["stop_pos"].append(pos)
    return rows


def genomes():
    out, lrows, hrows = [], [], []
    qlen = opossum_len()
    for g in table("genomes.tsv"):
        lab = g["label"]
        win = [l.rstrip("\n").split("\t") for l in open(WORK / "interval" / f"{lab}.windows.tsv")]
        anchors = {w[1]: (w[2], int(w[3]), int(w[4])) for w in win if w[0] == "anchor"}
        windows = [(w[2], int(w[3]), int(w[4])) for w in win if w[0] == "window"]
        mp = pd.DataFrame(parse_miniprot(WORK / "miniprot" / f"{lab}.out"))
        op = mp[mp["query"] == "opossum"] if len(mp) else mp
        inwin = op[op.apply(lambda r: any(r.contig == c and r.tstart <= e and r.tend >= s for c, s, e in windows),
                            axis=1)] if len(op) else op
        best = inwin.sort_values("score", ascending=False).iloc[0] if len(inwin) else None
        best_any = op.sort_values("score", ascending=False).iloc[0] if len(op) else None
        tb = pd.read_csv(WORK / "interval" / f"{lab}.tblastn.tsv", sep="\t", names=COLS + ["sframe", "sseq"])
        tb = tb[tb["evalue"] < 1e-5].sort_values("bitscore", ascending=False)
        covered, stops, kept = set(), 0, 0
        for h in tb.itertuples():  # non-redundant HSPs: skip one whose query span is mostly covered already
            span = set(range(h.qstart, h.qend + 1))
            if len(span & covered) > 0.5 * len(span):
                continue
            covered |= span
            stops += h.sseq.count("*")
            kept += 1
            hrows.append(dict(genome=lab, group=g["group"], qstart=h.qstart, qend=h.qend, pident=h.pident,
                              evalue=h.evalue, bitscore=h.bitscore, stops=h.sseq.count("*"), sstart=h.sstart, send=h.send))
        same = ("human_GAD2" in anchors and "human_APBB1IP" in anchors and
                anchors["human_GAD2"][0] == anchors["human_APBB1IP"][0])
        # intact: an alignment in the interval with no frameshift or stop over at least 70% of the protein
        intact = best is not None and best["qcov"] >= 0.7 and best["n_fs"] == 0 and best["n_stop"] == 0
        status = "intact" if intact else ("remnant" if (kept > 0 or best is not None) else "none")
        out.append(dict(genome=lab, species=g["species"], group=g["group"], anchors_same_contig=same,
                        gad2=":".join(map(str, anchors.get("human_GAD2", ("", "", "")))),
                        apbb1ip=":".join(map(str, anchors.get("human_APBB1IP", ("", "", "")))),
                        interval_bp=sum(e - s + 1 for _, s, e in windows), status=status,
                        mp_qcov=None if best is None else round(best["qcov"], 4),
                        mp_identity=None if best is None else best["identity"],
                        mp_fs=None if best is None else int(best["n_fs"]),
                        mp_stop=None if best is None else int(best["n_stop"]),
                        mp_locus=None if best is None else f"{best['contig']}:{best['tstart']}-{best['tend']}",
                        best_any_qcov=None if best_any is None else round(best_any["qcov"], 4),
                        best_any_fs=None if best_any is None else int(best_any["n_fs"]),
                        best_any_stop=None if best_any is None else int(best_any["n_stop"]),
                        best_any_locus=None if best_any is None else
                        f"{best_any['contig']}:{best_any['tstart']}-{best_any['tend']}",
                        tblastn_hsps=kept, tblastn_qcov=round(len(covered) / qlen, 4), tblastn_stops=stops,
                        tblastn_best_evalue=tb["evalue"].min() if len(tb) else None))
        if best is not None:
            for p in best["fs_pos"]:
                lrows.append(dict(genome=lab, group=g["group"], kind="frameshift", pos=p))
            for p in best["stop_pos"]:
                lrows.append(dict(genome=lab, group=g["group"], kind="stop", pos=p))
    df = pd.DataFrame(out)
    df.to_csv(RES / "genomes.tsv", sep="\t", index=False)
    pd.DataFrame(hrows).sort_values(["genome", "qstart"]).to_csv(RES / "hsps.tsv", sep="\t", index=False)
    pd.DataFrame(lrows, columns=["genome", "group", "kind", "pos"]).sort_values(["genome", "pos"]).to_csv(
        RES / "lesions.tsv", sep="\t", index=False)
    return df


def external():
    """Copy the few values that 03_numbers.py needs from the downloads, so that the figures stage reads only results/."""
    e = json.load(open(DL / "ensembl" / "ENSG00000284951.json"))
    c = json.load(open(DL / "ensembl" / "compara_zebrafish_nell3.json"))["data"][0]["homologies"]
    if len(c) != 1:
        raise RuntimeError(f"expected one human orthologue of zebrafish nell3, got {len(c)}")
    x = dict(opossum_len=opossum_len(), ensembl_biotype=e["biotype"], ensembl_start=int(e["start"]),
             ensembl_end=int(e["end"]), compara_nell3_type=c[0]["type"],
             compara_nell3_human=json.load(open(DL / "ensembl" / f"{c[0]['id']}.json"))["display_name"])
    with open(RES / "external.json", "w") as f:
        json.dump(x, f, indent=1, sort_keys=True)
        f.write("\n")
    return x


def main():
    RES.mkdir(exist_ok=True)
    p = panel()
    print(p.to_string(index=False))
    print(pfam().to_string(index=False))
    print(nell().to_string(index=False))
    print(genomes().to_string(index=False))
    print(external())


if __name__ == "__main__":
    main()
