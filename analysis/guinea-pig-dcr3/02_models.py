"""Parse the miniprot alignments of the queries to each assembly.

Reads DATA/work/mp_<asm>.gff (miniprot --gff --trans). For every alignment records the query, locus, score, share of
the human protein aligned, identity, frameshifts, and in-frame stops, and writes its translated model to
DATA/work/models.faa for the reverse search against the human proteome. Writes results/alignments.tsv.
"""
import re

import numpy as np
import pandas as pd

from common import ASM, RES, WORK


def parse(path, asm):
    rows, cur = [], None
    for line in open(path):
        if line.startswith("##PAF"):
            f = line.rstrip("\n").split("\t")
            if f[5] == "*":          # unmapped query (miniprot -u)
                cur = None
                continue
            tags = {t.split(":", 2)[0]: t.split(":", 2)[2] for t in f[13:] if t.count(":") >= 2}
            cur = dict(asm=asm, query=f[1], qlen=int(f[2]), qs=int(f[3]), qe=int(f[4]), strand=f[5], contig=f[6],
                       start=int(f[8]), end=int(f[9]), AS=int(tags["AS"]), fs=int(tags.get("fs", 0)),
                       st=int(tags.get("st", 0)), identity=np.nan, n_cds=0, introns="", seq="")
            rows.append(cur)
        elif line.startswith("##STA") and cur is not None:
            cur["seq"] = line.rstrip("\n").split("\t")[1].replace("*", "X")
        elif cur is not None and "\tmRNA\t" in line:
            m = re.search(r"Identity=([\d.]+)", line)
            cur["identity"] = float(m.group(1)) if m else np.nan
        elif cur is not None and "\tCDS\t" in line:
            f = line.split("\t")
            cur["n_cds"] += 1
            cur.setdefault("cds", []).append((int(f[3]), int(f[4])))
    d = pd.DataFrame(rows)
    if d.empty:
        raise SystemExit(f"no alignments parsed from {path}")
    d["cov"] = (d.qe - d.qs) / d.qlen
    # introns as gaps between consecutive CDS segments, in genome coordinates (1-based, inclusive)
    def introns(c):
        if not isinstance(c, list) or len(c) < 2:
            return ""
        c = sorted(c)
        return ";".join(f"{a[1] + 1}-{b[0] - 1}" for a, b in zip(c[:-1], c[1:]) if b[0] - a[1] > 1)
    d["introns"] = d["cds"].map(introns) if "cds" in d else ""
    return d.drop(columns=["cds"], errors="ignore")


A = pd.concat([parse(WORK / f"mp_{a}.gff", a) for a in ASM], ignore_index=True)
A = A.sort_values(["asm", "query", "AS", "contig", "start"], ascending=[True, True, False, True, True]).reset_index(drop=True)
A["rank"] = A.groupby(["asm", "query"]).cumcount() + 1
A["model"] = A.asm + "|" + A["query"] + "|" + A["rank"].astype(str)
with open(WORK / "models.faa", "w") as o:
    for _, r in A.iterrows():
        if len(r.seq) >= 20:
            o.write(f">{r.model}\n{r.seq}\n")
cols = ["model", "asm", "query", "rank", "contig", "start", "end", "strand", "AS", "qlen", "qs", "qe", "cov", "identity",
        "fs", "st", "n_cds", "introns"]
A[cols].round({"cov": 4}).to_csv(RES / "alignments.tsv", sep="\t", index=False)
print(A.groupby("asm").size().to_string())
