"""Build the scan's input alignments from public files: scan_species.tsv, human_mane.faa, and the projected protein
alignments (30 parquet chunks).

    python3 00_build_inputs.py STAGE [NPROC]
      species  scan_species.tsv: species_panel.tsv plus the NCBI proteome URL of each assembly
      fetch    download MANE v1.5, the 62 proteomes, and their NCBI feature tables (existing non-empty files are kept);
               md5 of every download in results/build_input_files.tsv
      human    human_mane.faa: the MANE Select protein of every MANE gene with a protein (19,293)
      rbh      DIAMOND searches in both directions and ortholog selection; counts in results/build_orthologs.tsv
      align    per gene, MAFFT alignment of the human protein with its orthologs, projected onto human coordinates,
               written as 30 parquet chunks
      all      every stage in order (run_all.sh submits this as build_inputs.sbatch)

Outputs go to $BB_DATA/bowhead-leverage/build/ (scan_species.tsv, human_mane.faa, rbh/, proj/chunk_*.parquet);
downloads to $BB_DATA/bowhead-leverage/dl/ (mane/, proteomes/). DIAMOND and MAFFT come from $BB_TOOLS_BIN if set,
else PATH (used here: DIAMOND 2.2.9, MAFFT v7.526). Finished DIAMOND searches (build/rbh/) and alignment chunks
(build/proj/) are kept, so a requeued job resumes; delete both folders to rebuild after changing a parameter.

Method
  Species. species_panel.tsv lists each annotation (assembly accession), its role (scan, alt, or outgroup), its
    origin group for the convergence rule, and the 447-way tree tip it is placed on; these columns are assigned by
    hand (README). Roles alt and outgroup are aligned with the rest but not scanned.
  Proteomes. NCBI RefSeq annotations (GCF), two GenBank annotations (GCA: the humpback whale and the chromosome-level
    narwhal assembly), and the bowhead 2015 protein set (bowhead-whale.org). Every protein of a proteome, all isoforms
    included, enters the search; feature tables map proteins to genes (GeneID, else locus tag; the bowhead set has
    one transcript per gene).
  Orthologs. DIAMOND blastp (default sensitivity and E-value) of the human MANE proteins against the proteome
    (25 targets per query) and of the proteome against the human MANE proteins (5 targets). A human protein's best
    hit is the proteome protein with the highest bit score (ties: the longer protein, then the first accession); the
    pair is a reciprocal best hit when that protein's best human hit (ties: the first in human_mane.faa) is the same
    human protein. A pair is kept when (i) its alignment covers at least half of the human protein (MIN_QCOV) and
    (ii) no protein of another gene of the same species whose best human hit is the same human protein scores at
    least 0.9 times the pair's bit score (MAX_PARALOG_RATIO), which removes genes with close in-paralogs such as
    retrocopies and recent duplicates.
  Alignment. For each human gene, the human protein (first) and its kept ortholog from every species (in
    scan_species.tsv order) are aligned together with MAFFT FFT-NS-i (MAFFT_ARGS). Projection keeps the alignment
    columns where human has a residue: one row per species and gene (columns gene, code, seq), a string as long as
    the human protein, with '-' where the species has a gap.
  Chunks. Genes with at least one ortholog, sorted by Ensembl gene ID and dealt round-robin into 30 chunks, in that
    order within a chunk.
"""
import gzip
import hashlib
import os
import re
import shutil
import subprocess
import sys
import urllib.request
import zipfile
from multiprocessing import Pool
from pathlib import Path

import pandas as pd

from common import BUILT as BUILD, DATA, HERE, RES, SLUG, read_fasta

DLP = DATA / SLUG / "dl" / "proteomes"
DLM = DATA / SLUG / "dl" / "mane"
RBH = BUILD / "rbh"
MANE_V = "1.5"
MANE_URL = f"https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_{MANE_V}"
MANE_SUM = f"MANE.GRCh38.v{MANE_V}.summary.txt.gz"
MANE_FAA = f"MANE.GRCh38.v{MANE_V}.ensembl_protein.faa.gz"
BOWHEAD_URL = "http://www.bowhead-whale.org/static/downloads/bowhead_whale_proteins.zip"
N_CHUNKS = 30
UA = "Mozilla/5.0 (X11; Linux x86_64)"
FWD_ARGS = ["--max-target-seqs", "25"]   # DIAMOND default sensitivity and E-value (1e-3)
REV_ARGS = ["--max-target-seqs", "5"]
MIN_QCOV = 0.5            # the best hit's alignment covers at least half of the human protein
MAX_PARALOG_RATIO = 0.9   # in-paralog filter (see Method)
MAFFT_ARGS = ["--retree", "2", "--maxiterate", "2", "--anysymbol"]   # FFT-NS-i; keep U, B, Z, J, and X


def tool(name):
    b = os.environ.get("BB_TOOLS_BIN")
    path = str(Path(b) / name) if b else shutil.which(name)
    if not path or not Path(path).exists():
        raise SystemExit(f"{name} not found (set BB_TOOLS_BIN or put it on PATH)")
    return path


def run(cmd, **kw):
    subprocess.run(cmd, check=True, **kw)


def fetch(url, dest):
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 0:
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    print(f"get  {url}", flush=True)
    run(["curl", "-fsSL", "-A", UA, "--retry", "8", "--retry-delay", "15", "--retry-all-errors", "-o",
         f"{dest}.part", url])
    os.replace(f"{dest}.part", dest)


def write_fasta(fn, recs, width=60):
    with open(fn, "w") as fh:
        for name, seq in recs:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")


def species_table():
    return pd.read_csv(BUILD / "scan_species.tsv", sep="\t", dtype=str).fillna("")


def proteome_file(code):
    return DLP / f"{code}.faa.gz"


# ---- stages -------------------------------------------------------------------------------------------------------

def stage_species():
    """NCBI proteome URL of each assembly: the one assembly directory under genomes/all whose name starts with the
    accession; the bowhead protein set comes from bowhead-whale.org."""
    sp = pd.read_csv(HERE / "species_panel.tsv", sep="\t", dtype=str).fillna("")
    urls = []
    for acc in sp.assembly:
        if not acc.startswith(("GCF_", "GCA_")):
            assert acc == "bowhead_whale_org", acc
            urls.append(BOWHEAD_URL)
            continue
        pre, num = acc.split("_")
        n = num.split(".")[0]
        d = f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{pre}/{n[0:3]}/{n[3:6]}/{n[6:9]}/"
        req = urllib.request.Request(d, headers={"User-Agent": UA})
        html = urllib.request.urlopen(req, timeout=120).read().decode()
        names = sorted(set(re.findall(r'href="(%s_[^"/]+)/"' % re.escape(acc), html)))
        assert len(names) == 1, (acc, names)
        urls.append(f"{d}{names[0]}/{names[0]}_protein.faa.gz")
    sp["proteome_url"] = urls
    BUILD.mkdir(parents=True, exist_ok=True)
    sp.to_csv(BUILD / "scan_species.tsv", sep="\t", index=False)
    print(f"scan_species.tsv: {len(sp)} proteomes")


def stage_fetch():
    fetch(f"{MANE_URL}/{MANE_SUM}", DLM / MANE_SUM)
    fetch(f"{MANE_URL}/{MANE_FAA}", DLM / MANE_FAA)
    for code, url in zip(*species_table()[["code", "proteome_url"]].T.values):
        if url.endswith(".zip"):
            z = DLP / Path(url).name
            fetch(url, z)
            if not proteome_file(code).exists():
                with zipfile.ZipFile(z) as zf:
                    fa = [n for n in zf.namelist() if n.endswith((".fa", ".fasta", ".faa"))]
                    assert len(fa) == 1, zf.namelist()
                    with gzip.open(f"{proteome_file(code)}.part", "wb") as out:
                        out.write(zf.read(fa[0]))
                os.replace(f"{proteome_file(code)}.part", proteome_file(code))
        else:
            fetch(url, proteome_file(code))
            fetch(url.replace("_protein.faa.gz", "_feature_table.txt.gz"), DLP / f"{code}.feature_table.txt.gz")
    # md5 of every downloaded file (NCBI may replace an annotation under the same accession)
    rows = [(MANE_SUM, f"{MANE_URL}/{MANE_SUM}", DLM / MANE_SUM), (MANE_FAA, f"{MANE_URL}/{MANE_FAA}", DLM / MANE_FAA)]
    for code, url in zip(*species_table()[["code", "proteome_url"]].T.values):
        if url.endswith(".zip"):
            rows.append((Path(url).name, url, DLP / Path(url).name))
        else:
            ft = url.replace("_protein.faa.gz", "_feature_table.txt.gz")
            rows += [(Path(url).name, url, proteome_file(code)),
                     (Path(ft).name, ft, DLP / f"{code}.feature_table.txt.gz")]
    md5 = pd.DataFrame([dict(file=n, url=u, bytes=f.stat().st_size, md5=hashlib.md5(f.read_bytes()).hexdigest())
                        for n, u, f in rows])
    RES.mkdir(exist_ok=True)
    md5.to_csv(RES / "build_input_files.tsv", sep="\t", index=False)


def stage_human():
    """MANE Select protein of each MANE gene with a protein (summary-file order), named ENSG|symbol."""
    sm = pd.read_csv(DLM / MANE_SUM, sep="\t", dtype=str)
    sel = sm[sm.MANE_status == "MANE Select"]
    with gzip.open(DLM / MANE_FAA, "rt") as fh:
        prot, cur = {}, None
        for line in fh:
            if line.startswith(">"):
                cur = line[1:].split()[0]
                prot[cur] = []
            else:
                prot[cur].append(line.strip())
    prot = {k: "".join(v).rstrip("*") for k, v in prot.items()}
    recs = [(f"{g.split('.')[0]}|{s}", prot[p]) for g, s, p in zip(sel.Ensembl_Gene, sel.symbol, sel.Ensembl_prot)
            if p in prot]
    assert len({r[0] for r in recs}) == len(recs)
    write_fasta(BUILD / "human_mane.faa", recs)
    print(f"human_mane.faa: {len(recs)} proteins ({len(sel) - len(recs)} MANE Select genes have no protein)")


FMT = ["qseqid", "sseqid", "bitscore", "evalue", "pident", "qstart", "qend", "sstart", "send"]
COLS = ["q", "s", "bits", "evalue", "pident", "qs", "qe", "ss", "se"]


def diamond_one(args):
    """Both DIAMOND searches for one proteome; raw hits kept as RBH/<code>.fwd.tsv.gz and .rev.tsv.gz."""
    code, threads = args
    fwd, rev = RBH / f"{code}.fwd.tsv.gz", RBH / f"{code}.rev.tsv.gz"
    if fwd.exists() and rev.exists():
        return code
    dmd, tmp = tool("diamond"), RBH / f"tmp_{code}"
    tmp.mkdir(parents=True, exist_ok=True)
    common = ["--threads", str(threads), "--quiet", "--tmpdir", str(tmp), "--compress", "1", "--outfmt", "6", *FMT]
    run([dmd, "makedb", "--in", str(proteome_file(code)), "-d", str(tmp / "db"), "--quiet", "--threads", str(threads)])
    run([dmd, "blastp", "-q", str(BUILD / "human_mane.faa"), "-d", str(tmp / "db"), "-o", str(tmp / "fwd.tsv"),
         *FWD_ARGS, *common])
    run([dmd, "blastp", "-q", str(proteome_file(code)), "-d", str(RBH / "human"), "-o", str(tmp / "rev.tsv"),
         *REV_ARGS, *common])
    os.replace(tmp / "fwd.tsv.gz", fwd)
    os.replace(tmp / "rev.tsv.gz", rev)
    shutil.rmtree(tmp)
    print(f"{code}: DIAMOND done", flush=True)
    return code


def gene_of(code):
    """Protein accession -> gene, from the NCBI feature table (GeneID, else locus tag); the bowhead set has one
    transcript per gene (bmy_NNNNNT0)."""
    ft = DLP / f"{code}.feature_table.txt.gz"
    if not ft.exists():
        return None
    t = pd.read_csv(ft, sep="\t", dtype=str, usecols=["# feature", "product_accession", "GeneID", "locus_tag"])
    t = t[(t["# feature"] == "CDS") & t.product_accession.notna()].drop_duplicates("product_accession")
    return dict(zip(t.product_accession, t.GeneID.fillna(t.locus_tag)))


def rbh_select(code, hum_len, hum_order, prot_len):
    """Reciprocal best hits with two filters (see the module docstring)."""
    fwd = pd.read_csv(RBH / f"{code}.fwd.tsv.gz", sep="\t", names=COLS, dtype={"q": str, "s": str})
    rev = pd.read_csv(RBH / f"{code}.rev.tsv.gz", sep="\t", names=COLS, dtype={"q": str, "s": str})
    if fwd.empty or rev.empty:
        raise SystemExit(f"{code}: empty DIAMOND output (forward {len(fwd)}, reverse {len(rev)} rows)")
    g = gene_of(code)
    gene = (lambda p: g[p]) if g is not None else (lambda p: re.sub(r"T\d+$", "", p))
    # best hit = highest bit score; ties go to the longer protein, then the first accession (forward), or to the
    # first human protein in human_mane.faa order (reverse)
    fwd["slen"] = fwd.s.map(prot_len)
    bf = fwd.sort_values(["q", "bits", "slen", "s"], ascending=[True, False, False, True]).drop_duplicates("q")
    rev["hord"] = rev.s.map(hum_order)
    br = rev.sort_values(["q", "bits", "hord"], ascending=[True, False, True]).drop_duplicates("q")
    back = dict(zip(br.q, br.s))
    pairs = bf[[back.get(s) == q for q, s in zip(bf.q, bf.s)]].copy()
    pairs["qcov"] = (pairs.qe - pairs.qs + 1) / pairs.q.map(hum_len)
    # in-paralogs: the best bit score to the same human protein among proteins of other genes whose best hit it is
    br["gene"] = [gene(p) for p in br.q]
    comp = br.groupby(["s", "gene"]).bits.max()
    comp = {h: grp.droplevel(0) for h, grp in comp.groupby(level=0)}
    co = []
    for h, p, b in zip(pairs.q, pairs.s, pairs.bits):
        c = comp.get(h)
        c = c[c.index != gene(p)] if c is not None else c
        co.append(float(c.max()) / b if c is not None and len(c) else 0.0)
    pairs["paralog_ratio"] = co
    keep = pairs[(pairs.qcov >= MIN_QCOV) & (pairs.paralog_ratio < MAX_PARALOG_RATIO)]
    out = keep[["q", "s", "bits", "pident", "qcov", "paralog_ratio"]].rename(columns={"q": "human", "s": "protein"})
    out.to_csv(RBH / f"{code}.tsv", sep="\t", index=False)
    summ = dict(code=code, proteins=len(prot_len), reciprocal_best_hits=len(pairs),
                below_coverage=int((pairs.qcov < MIN_QCOV).sum()),
                with_inparalog=int(((pairs.qcov >= MIN_QCOV) & (pairs.paralog_ratio >= MAX_PARALOG_RATIO)).sum()),
                orthologs=len(out))
    print(summ, flush=True)
    return summ


def stage_rbh(nproc):
    RBH.mkdir(parents=True, exist_ok=True)
    if not (RBH / "human.dmnd").exists():
        run([tool("diamond"), "makedb", "--in", str(BUILD / "human_mane.faa"), "-d", str(RBH / "human"), "--quiet"])
    codes = list(species_table().code)
    per = 4 if nproc >= 4 else 1
    with Pool(max(1, nproc // per)) as pool:
        list(pool.imap_unordered(diamond_one, [(c, per) for c in codes]))
    hum = read_fasta(BUILD / "human_mane.faa")
    hum_len = {k: len(v) for k, v in hum.items()}
    hum_order = {k: i for i, k in enumerate(hum)}
    summ = []
    for code in codes:
        prot_len = {k: len(v) for k, v in read_proteome(code, None).items()}
        summ.append(rbh_select(code, hum_len, hum_order, prot_len))
    RES.mkdir(exist_ok=True)
    pd.DataFrame(summ).to_csv(RES / "build_orthologs.tsv", sep="\t", index=False)


G = {}


def read_proteome(code, keep):
    out, cur, buf = {}, None, []
    with gzip.open(proteome_file(code), "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None and (keep is None or cur in keep):
                    out[cur] = "".join(buf).rstrip("*")
                cur, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if cur is not None and (keep is None or cur in keep):
        out[cur] = "".join(buf).rstrip("*")
    assert keep is None or set(out) == set(keep), (code, len(set(keep) - set(out)))
    return out


def align_gene(gene):
    hum, orth = G["hum"][gene], G["orth"][gene]
    if not orth:
        return gene, []
    fa = f">human\n{hum}\n" + "".join(f">{code}\n{seq}\n" for code, seq in orth)
    res = subprocess.run([G["mafft"], *MAFFT_ARGS, "--thread", "1", "-"], input=fa, capture_output=True, text=True,
                         check=True)
    aln = read_fasta_text(res.stdout)
    h = aln["human"]
    if h.replace("-", "").upper() != hum:
        raise RuntimeError(f"{gene}: aligned human sequence differs from the input")
    cols = [i for i, c in enumerate(h) if c != "-"]
    rows = []
    for code, _ in orth:
        a = aln[code]
        rows.append((gene, code, "".join(a[i] for i in cols).upper()))
    return gene, rows


def read_fasta_text(txt):
    seqs, cur = {}, None
    for line in txt.splitlines():
        if line.startswith(">"):
            cur = line[1:].strip()
            seqs[cur] = []
        elif cur is not None:
            seqs[cur].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def stage_align(nproc):
    """Per-chunk parquet files of projected sequences (genes sorted by Ensembl gene ID and dealt round-robin). Genes
    are aligned longest first across all chunks, and each chunk is written once all its genes are done."""
    hum = read_fasta(BUILD / "human_mane.faa")
    sp = species_table()
    orth = {g: [] for g in hum}
    for code in sp.code:
        r = pd.read_csv(RBH / f"{code}.tsv", sep="\t", dtype=str)
        seqs = read_proteome(code, set(r.protein))
        for g, p in zip(r.human, r.protein):
            orth[g].append((code, seqs[p]))
    genes = sorted((g for g in hum if orth[g]), key=lambda g: g.split("|")[0])
    G.update(hum=hum, orth=orth, mafft=tool("mafft"))
    out = BUILD / "proj"
    out.mkdir(parents=True, exist_ok=True)
    fns = [out / f"chunk_{k:03d}.parquet" for k in range(N_CHUNKS)]
    chunk_of = {g: i % N_CHUNKS for i, g in enumerate(genes)}
    todo = [g for g in genes if not fns[chunk_of[g]].exists()]
    left = {k: sum(1 for g in todo if chunk_of[g] == k) for k in range(N_CHUNKS)}
    done = {}
    todo.sort(key=lambda g: -len(hum[g]) * len(orth[g]))
    with Pool(nproc) as pool:
        for gene, rows in pool.imap_unordered(align_gene, todo):
            k = chunk_of[gene]
            done[gene] = rows
            left[k] -= 1
            if left[k] == 0:
                df = pd.DataFrame([r for g in genes[k::N_CHUNKS] for r in done.pop(g)], columns=["gene", "code", "seq"])
                tmp = out / f".{fns[k].name}.{os.getpid()}.part"
                df.to_parquet(tmp, index=False)
                os.replace(tmp, fns[k])
                print(f"chunk {k}: {df.gene.nunique()} genes, {len(df)} rows", flush=True)
    assert all(f.exists() for f in fns)


STAGES = {"species": stage_species, "fetch": stage_fetch, "human": stage_human, "rbh": stage_rbh,
          "align": stage_align}


def main():
    if len(sys.argv) < 2 or sys.argv[1] not in list(STAGES) + ["all"]:
        raise SystemExit(__doc__)
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    todo = list(STAGES) if sys.argv[1] == "all" else [sys.argv[1]]
    for s in todo:
        f = STAGES[s]
        f(nproc) if s in ("rbh", "align") else f()


if __name__ == "__main__":
    main()
