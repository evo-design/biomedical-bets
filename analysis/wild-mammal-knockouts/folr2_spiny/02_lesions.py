"""Parse the miniprot alignments, name each genomic locus by its best-matching mouse query, and list the
frameshifts and in-frame stop codons of each gene's best alignment in query (protein) coordinates.

Inputs : DATA/wild-mammal-knockouts/folr2_spiny/miniprot/<label>.out  (miniprot --gff --aln --trans)
Outputs: results/alignments.tsv  every alignment (query, locus, coverage, identity, score, lesions)
         results/loci.tsv        one row per genome and gene: the locus named after that gene and its lesions
"""
import re

import pandas as pd

from common import MP, RES, FAMILIES, GENE_OF, assemblies

STOPS = {"taa", "tag", "tga"}


def lesions_from_cigar(cg, qs, qe):
    """Frameshift events (F, G operations) with the 1-based query position of the next residue. In miniprot's CIGAR,
    M and I consume n query residues, G and the split-codon introns U (phase 1) and V (phase 2) consume one, and D, F,
    and N consume none; the walk must end at the alignment's query end."""
    q = qs + 1
    out = []
    for n, op in re.findall(r"(\d+)([MIDFGNUV])", cg):
        n = int(n)
        if op in "MI":
            q += n
        elif op == "G":
            out.append(q)
            q += 1
        elif op in "UV":
            q += 1
        elif op == "F":
            out.append(q)
    if q - 1 != qe:
        raise RuntimeError(f"CIGAR walk ends at query residue {q - 1}, alignment ends at {qe}")
    return out


def stops_from_alignment(ata, aqa, qs, qe):
    """In-frame stop codons: '*' in the translated target row, at the query residue in the same column. A stop
    after the last aligned query residue is the gene's own stop codon and is not counted."""
    q = qs
    out = []
    for i in range(min(len(ata), len(aqa))):
        if aqa[i].isalpha():
            q += 1
        if ata[i] == "*":
            pos = q if aqa[i].isalpha() else q + 1
            if pos <= qe:
                out.append(pos)
    return out


def parse(fn, genome):
    rows = []
    cur = None
    for line in open(fn):
        if line.startswith("##PAF"):
            if cur is not None:
                rows.append(cur)
            p = line.rstrip("\n").split("\t")[1:]
            tags = {}
            for x in p[12:]:
                k, _, v = x.split(":", 2)
                tags[k] = v
            qs, qe, qlen = int(p[2]), int(p[3]), int(p[1])
            cur = dict(genome=genome, query=p[0], qlen=qlen, qstart=qs + 1, qend=qe, qcov=(qe - qs) / qlen,
                       strand=p[4], contig=p[5], tstart=int(p[7]) + 1, tend=int(p[8]), score=int(tags["AS"]),
                       n_fs=int(tags.get("fs", 0)), n_stop=int(tags.get("st", 0)),
                       fs_pos=lesions_from_cigar(tags["cg"], qs, qe), stop_pos=[], identity=None, _ata="", _aqa="")
        elif line.startswith("##ATA") and cur is not None:
            cur["_ata"] = line.rstrip("\n").split("\t", 1)[1]
        elif line.startswith("##AQA") and cur is not None:
            cur["_aqa"] = line.rstrip("\n").split("\t", 1)[1]
        elif "\tmRNA\t" in line and cur is not None and cur["identity"] is None:
            a = dict(kv.split("=", 1) for kv in line.rstrip("\n").split("\t")[8].split(";") if "=" in kv)
            if a.get("Target", "").split(" ")[0] != cur["query"]:
                raise RuntimeError(f"{fn}: mRNA line does not follow its PAF record ({cur['query']})")
            cur["identity"] = float(a["Identity"])
    if cur is not None:
        rows.append(cur)
    for r in rows:
        r["stop_pos"] = stops_from_alignment(r.pop("_ata"), r.pop("_aqa"), r["qstart"] - 1, r["qend"])
        if len(r["fs_pos"]) != r["n_fs"]:
            print(f"WARNING {genome} {r['query']} {r['contig']}:{r['tstart']}: {len(r['fs_pos'])} frameshift ops, fs tag {r['n_fs']}")
        if len(r["stop_pos"]) != r["n_stop"]:
            print(f"WARNING {genome} {r['query']} {r['contig']}:{r['tstart']}: {len(r['stop_pos'])} stops in alignment, st tag {r['n_stop']}")
    if not rows:
        raise RuntimeError(f"no alignments in {fn}")
    return rows


def assign(df, members, min_cov=0.5):
    """Greedy best-hit assignment within a gene family. Mouse-query alignments covering at least half of the query
    are taken in order of decreasing score; each claims its genomic span for its gene unless the gene already has a
    locus or the span overlaps a span claimed before. A chimeric alignment that bridges two neighbouring genes
    therefore loses to the better-scoring alignment of the neighbour's own query."""
    cand = df[df["query"].isin(members) & (df["qcov"] >= min_cov)].sort_values(
        ["score", "contig", "tstart"], ascending=[False, True, True])
    claimed, home = [], {}
    for r in cand.itertuples():
        gene = GENE_OF[r.query]
        if gene in home:
            continue
        if any(c == r.contig and r.tstart <= e and r.tend >= s for c, s, e in claimed):
            continue
        claimed.append((r.contig, r.tstart, r.tend))
        home[gene] = r
    return home


def main():
    RES.mkdir(exist_ok=True)
    allrows, locrows = [], []
    for a in assemblies():
        fn = MP / f"{a['label']}.out"
        if not fn.exists():
            raise FileNotFoundError(fn)
        df = pd.DataFrame(parse(fn, a["label"]))
        df["genome"] = a["label"]
        allrows.append(df)
        for fam, members in FAMILIES.items():
            home = assign(df, members)
            for m in members:
                gene = GENE_OF[m]
                if gene not in home:
                    locrows.append(dict(genome=a["label"], species=a["species"], group=a["group"], gene=gene,
                                        query=m, found=False))
                    continue
                h = home[gene]
                # the gene's mouse alignment, then the human query's best alignment overlapping the same span
                rows = [h]
                for hq in [q for q in GENE_OF if q.startswith("h_") and GENE_OF[q] == gene]:
                    o = df[(df["query"] == hq) & (df["contig"] == h.contig) & (df["tstart"] <= h.tend) &
                           (df["tend"] >= h.tstart)].sort_values("score", ascending=False)
                    if not o.empty:
                        rows.append(next(o.itertuples()))
                for r in rows:
                    locrows.append(dict(genome=a["label"], species=a["species"], group=a["group"], gene=gene,
                                        query=r.query, found=True, locus=f"{h.contig}:{h.tstart}-{h.tend}",
                                        qstart=r.qstart, qend=r.qend, qlen=r.qlen, qcov=round(r.qcov, 4),
                                        identity=r.identity, score=r.score, n_fs=r.n_fs, n_stop=r.n_stop,
                                        fs_pos=",".join(map(str, r.fs_pos)), stop_pos=",".join(map(str, r.stop_pos))))
    al = pd.concat(allrows, ignore_index=True)
    al["fs_pos"] = al["fs_pos"].map(lambda x: ",".join(map(str, x)))
    al["stop_pos"] = al["stop_pos"].map(lambda x: ",".join(map(str, x)))
    al["qcov"] = al["qcov"].round(4)
    cols = ["genome", "query", "contig", "tstart", "tend", "strand", "qstart", "qend", "qlen", "qcov", "identity",
            "score", "n_fs", "n_stop", "fs_pos", "stop_pos"]
    al[cols].sort_values(["genome", "query", "contig", "tstart", "score"]).to_csv(
        RES / "alignments.tsv", sep="\t", index=False)
    lo = pd.DataFrame(locrows)
    lo.sort_values(["genome", "gene", "query"]).to_csv(RES / "loci.tsv", sep="\t", index=False)
    print("alignments:", len(al), "loci rows:", len(lo))


if __name__ == "__main__":
    main()
