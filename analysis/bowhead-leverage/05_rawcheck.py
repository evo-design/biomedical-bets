"""Are bowhead residues at long-lived convergent hits, and published bowhead-specific residues, encoded in the raw
genome sequence?

Sites: 80 bowhead-carried LL hits drawn at random (seed 226) from the base scan, and published residues (HDAC2 68, 95,
and 133 from the 2015 bowhead genome paper; MYT1 820 from a 2025 cetacean study; VEGFD 174 from the 2014 bowhead
transcriptome paper). For each site the human MANE protein window (site +-30 residues) is searched with tblastn
against the bowhead 2015 scaffolds and two right whale genomes (Eubalaena japonica GCA_004363455.1 and E. glacialis
GCF_028564815.1). Residue call: among HSPs of at least 20 residues covering the site, the one with the highest percent
identity (ties: bit score). 06_published.py looks at the published residues in more detail.

A random hit is classed as: real (bowhead raw residue = hit residue, both right whale genomes called and neither raw
residue = it), real in one right whale (as real, but one right whale genome has no HSP covering the site), absent
from the bowhead scaffolds (bowhead raw residue differs from the annotated one), or shared with right whales (bowhead
raw = hit residue and a right whale raw residue = it too, though the E. glacialis annotation lacks it).

    python3 05_rawcheck.py NTHREADS
Outputs: results/rawcheck_sites.tsv, results/rawcheck_summary.json; BLAST databases in $WORK/blastdb (also used by
06_published.py).
"""
import glob
import io
import json
import subprocess
import sys
import zipfile

import numpy as np
import pandas as pd

from common import BOW, DL, EGL, HUMFAA, PROJ, RES, WORK, read_fasta

NT = sys.argv[1]
W, NSAMPLE, SEED = 30, 80, 226
DB = WORK / "blastdb"
DB.mkdir(parents=True, exist_ok=True)
GENOMES = {"bowhead": f"unzip -p {DL / 'bowhead' / 'bowhead_whale_scaffolds.zip'} scaffolds.fasta",
           "E_japonica": f"zcat {DL / 'genomes' / 'GCA_004363455.1_EubJap_v1_BIUU_genomic.fna.gz'}",
           "E_glacialis": f"zcat {DL / 'genomes' / 'GCF_028564815.1_mEubGla1.1.hap2._XY_genomic.fna.gz'}"}
FMT = "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qseq sseq"
PUBLISHED = [("HDAC2", 68, "published_genome_2015"), ("HDAC2", 95, "published_genome_2015"),
             ("HDAC2", 133, "published_genome_2015"), ("MYT1", 820, "published_cetacean_2025"),
             ("VEGFD", 174, "published_transcriptome_2014")]


def run(cmd):
    r = subprocess.run(["bash", "-c", "set -euo pipefail; " + cmd], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"command failed: {cmd}\n{r.stderr[:1000]}")
    return r.stdout


for name, src in GENOMES.items():
    if not (DB / f"{name}.done").exists():
        run(f"{src} | makeblastdb -in - -dbtype nucl -title {name} -out {DB / name} -max_file_sz 4GB")
        (DB / f"{name}.done").touch()
if not (DB / "bowhead_prot.done").exists():
    with zipfile.ZipFile(DL / "bowhead" / "bowhead_whale_proteins.zip") as z:
        fa = [n for n in z.namelist() if n.endswith((".fa", ".fasta", ".faa", ".pep"))]
        assert len(fa) == 1, z.namelist()
        (WORK / "bowhead_proteins.faa").write_bytes(z.read(fa[0]))
    run(f"makeblastdb -in {WORK / 'bowhead_proteins.faa'} -dbtype prot -out {DB / 'bowhead_prot'}")
    (DB / "bowhead_prot.done").touch()

hum = read_fasta(HUMFAA)
sym2key = {k.split("|")[1]: k for k in hum}
ll = pd.read_csv(RES / "base_LL_hits.tsv.gz", sep="\t")
bh = ll[ll.carriers.str.split(",").apply(lambda c: BOW in c)]
samp = bh.sample(n=NSAMPLE, random_state=SEED)
sites = [(r.symbol, int(r.pos), r.aa, "random_LL_hit") for r in samp.itertuples()]
sites += [(s, p, "", k) for s, p, k in PUBLISHED]
need = {sym2key[s] for s, _, _, _ in sites}
ann = {}
for fn in sorted(glob.glob(str(PROJ / "chunk_*.parquet"))):
    d = pd.read_parquet(fn)
    d = d[d.gene.isin(need) & d.code.isin([BOW, EGL])]
    for g, c, s in zip(d.gene, d.code, d.seq):
        ann[(g, c)] = s
rows, q = [], []
for sym, p, aa, kind in sites:
    key = sym2key[sym]
    H = hum[key]
    a, b = max(1, p - W), min(len(H), p + W)
    qid = f"{sym}_{p}"
    q.append(f">{qid}\n{H[a - 1:b]}\n")
    bs, es = ann.get((key, BOW)), ann.get((key, EGL))
    rows.append(dict(site=qid, symbol=sym, pos=p, kind=kind, X=aa, human=H[p - 1], qstart=a,
                     bowhead_annotated=bs[p - 1] if bs else "", right_whale_annotated=es[p - 1] if es else ""))
qf = WORK / "rawcheck_query.faa"
if not qf.exists() or qf.read_text() != "".join(q):      # cached tblastn results belong to the old query
    for name in GENOMES:
        (WORK / f"rawcheck_{name}.tsv").unlink(missing_ok=True)
    qf.write_text("".join(q))
res = pd.DataFrame(rows).drop_duplicates("site").set_index("site")


def call_sites(h, res):
    calls = {}
    for site, g in h.groupby("qseqid"):
        target = res.loc[site, "pos"] - res.loc[site, "qstart"] + 1
        best = None
        for hr in g.itertuples():
            if hr.length < 20 or not (hr.qstart <= target <= hr.qend):
                continue
            qi, resid = hr.qstart - 1, None
            for qc, sc in zip(hr.qseq, hr.sseq):
                if qc != "-":
                    qi += 1
                    if qi == target:
                        resid = sc
                        break
            if resid is None:
                continue
            k = (hr.pident, hr.bitscore)
            if best is None or k > best[0]:
                best = (k, resid, hr.pident, hr.sseqid)
        if best:
            calls[site] = best[1:]
    return calls


for name in GENOMES:
    out = WORK / f"rawcheck_{name}.tsv"
    if not out.exists():
        run(f"tblastn -db {DB / name} -query {qf} -evalue 1e-3 -max_target_seqs 20 -num_threads {NT} -db_gencode 1 "
            f"-outfmt '{FMT}' -out {out}.tmp && mv {out}.tmp {out}")
    h = pd.read_csv(out, sep="\t", header=None, names=FMT.split()[1:])
    assert len(h), f"no tblastn hits at all in {name}"
    calls = call_sites(h, res)
    res[f"{name}_raw"] = [calls.get(s, ("", np.nan, ""))[0] for s in res.index]
    res[f"{name}_pident"] = [calls.get(s, ("", np.nan, ""))[1] for s in res.index]
    res[f"{name}_contig"] = [calls.get(s, ("", np.nan, ""))[2] for s in res.index]

r = res[res.kind == "random_LL_hit"].copy()
called = r[r.bowhead_raw != ""]
not_rw = (called.bowhead_raw == called.X) & (called.E_japonica_raw != called.X) & (called.E_glacialis_raw != called.X)
n_rw_called = (called.E_japonica_raw != "").astype(int) + (called.E_glacialis_raw != "").astype(int)
real = not_rw & (n_rw_called == 2)
real_one = not_rw & (n_rw_called == 1)          # absent from the one right whale genome with an HSP over the site
assert not (not_rw & (n_rw_called == 0)).any(), "a bowhead-only site with no right whale call at all"
absent = called.bowhead_raw != called.X
shared = (called.bowhead_raw == called.X) & ((called.E_japonica_raw == called.X) | (called.E_glacialis_raw == called.X))
res["class"] = ""
res.loc[called.index[real], "class"] = "real"
res.loc[called.index[real_one], "class"] = "real_one_right_whale_called"
res.loc[called.index[absent], "class"] = "absent_from_bowhead_scaffolds"
res.loc[called.index[shared], "class"] = "shared_with_right_whales"
res.to_csv(RES / "rawcheck_sites.tsv", sep="\t")

summary = dict(n_bowhead_LL_hits=int(len(bh)), n_sampled=int(len(r)), n_callable=int(len(called)),
               n_real=int(real.sum()), n_real_one_right_whale=int(real_one.sum()), n_absent=int(absent.sum()), n_shared=int(shared.sum()),
               n_annotated_equals_X=int((called.bowhead_annotated == called.X).sum()),
               n_right_whale_annotated_X=int((r.right_whale_annotated == r.X).sum()),
               n_E_japonica_raw_X=int((called.E_japonica_raw == called.X).sum()),
               n_E_glacialis_raw_X=int((called.E_glacialis_raw == called.X).sum()),
               published={s: dict(res.loc[s, ["human", "bowhead_annotated", "bowhead_raw", "E_japonica_raw", "E_glacialis_raw"]])
                          for s in res.index if res.loc[s, "kind"] != "random_LL_hit"})
summary["published_windows"] = summary.pop("published")
json.dump(summary, open(RES / "rawcheck_summary.json", "w"), indent=1, default=str)
print(json.dumps(summary, indent=1, default=str))
