#!/usr/bin/env python3
"""Collapse each mammal proteome to one (longest) protein per annotated gene, and write the human MANE Select proteins.

Inputs (DATA = ${BB_DATA:-data}/mammal-carried-missense):
  proteomes/<tag>.protein.faa.gz + <tag>.genomic.gff.gz (NCBI), or <tag>.proteins.zip (bowhead whale, no GFF)
  mane/MANE.GRCh38.v1.5.summary.txt.gz, mane/MANE.GRCh38.v1.5.ensembl_protein.faa.gz
Outputs (DATA/work/proteomes/):
  <tag>.collapsed.faa  headers >tag|gene_symbol|geneid|protein_id (proteins without a GFF gene stay as their own gene)
  HUMAN_MANE.faa       MANE Select proteins, headers >HUMAN|symbol|ENSG|ENSP
  proteome_summary.tsv tag, n_proteins, n_genes_collapsed, n_unmapped_proteins, gff_used
Usage: 01_prep_proteomes.py [n_processes]
"""
import gzip, io, os, re, sys, zipfile
from multiprocessing import Pool

A = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.environ.get('BB_DATA', 'data'), 'mammal-carried-missense')
OUT = f'{DATA}/work/proteomes'


def read_fasta(handle):
    name, seq = None, []
    for line in handle:
        line = line.rstrip('\n')
        if line.startswith('>'):
            if name is not None:
                yield name, ''.join(seq)
            name, seq = line[1:], []
        else:
            seq.append(line.strip())
    if name is not None:
        yield name, ''.join(seq)


def gff_protein_map(path):
    """protein_id -> (gene_symbol, geneid) from CDS lines."""
    m = {}
    with gzip.open(path, 'rt') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.split('\t')
            if len(f) < 9 or f[2] != 'CDS':
                continue
            pm = re.search(r'protein_id=([^;\n]+)', f[8])
            if not pm or pm.group(1) in m:
                continue
            gm = re.search(r'gene=([^;\n]+)', f[8])
            gi = re.search(r'GeneID:(\d+)', f[8])
            m[pm.group(1)] = (gm.group(1) if gm else 'NA', gi.group(1) if gi else (gm.group(1) if gm else 'NA'))
    return m


def one(tag):
    zp = f'{DATA}/proteomes/{tag}.proteins.zip'
    if os.path.exists(zp):
        z = zipfile.ZipFile(zp)
        names = [n for n in z.namelist() if n.endswith(('.fasta', '.fa', '.faa'))]
        if len(names) != 1:
            raise RuntimeError(f'{tag}: expected one FASTA in the zip, found {names}')
        prots = list(read_fasta(io.TextIOWrapper(z.open(names[0]))))
        pmap, gffused = {}, 'none (bowhead headers)'
    else:
        prots = list(read_fasta(gzip.open(f'{DATA}/proteomes/{tag}.protein.faa.gz', 'rt')))
        pmap = gff_protein_map(f'{DATA}/proteomes/{tag}.genomic.gff.gz')
        gffused = f'{tag}.genomic.gff.gz'
        if not pmap:
            raise RuntimeError(f'{tag}: GFF gave no protein-gene mapping')
    if not prots:
        raise RuntimeError(f'{tag}: empty proteome')
    best, unmapped = {}, 0
    for name, seq in prots:
        pid = name.split()[0]
        seq = seq.rstrip('*')
        if pid in pmap:
            sym, gid = pmap[pid]
        else:
            unmapped += 1
            sym, gid = 'NA', 'P:' + pid
        if gid not in best or len(seq) > len(best[gid][2]):
            best[gid] = (sym, pid, seq)
    outfa = f'{OUT}/{tag}.collapsed.faa'
    with open(outfa + '.tmp', 'w') as out:
        for gid, (sym, pid, seq) in best.items():
            out.write(f'>{tag}|{sym}|{gid}|{pid}\n{seq}\n')
    os.replace(outfa + '.tmp', outfa)
    print(tag, len(prots), len(best), unmapped, gffused, flush=True)
    return (tag, len(prots), len(best), unmapped, gffused)


def main():
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    os.makedirs(OUT, exist_ok=True)
    tags = [l.split('\t')[0] for l in open(f'{A}/species.tsv').read().splitlines()[1:] if l.strip()]
    with Pool(nproc) as pool:
        rows = pool.map(one, tags)
    with open(f'{OUT}/proteome_summary.tsv', 'w') as out:
        out.write('tag\tn_proteins\tn_genes_collapsed\tn_unmapped_proteins\tgff\n')
        for r in rows:
            out.write('\t'.join(map(str, r)) + '\n')
    # human MANE Select proteins
    summ = {}
    with gzip.open(f'{DATA}/mane/MANE.GRCh38.v1.5.summary.txt.gz', 'rt') as fh:
        hdr = fh.readline().lstrip('#').rstrip('\n').split('\t')
        for line in fh:
            r = dict(zip(hdr, line.rstrip('\n').split('\t')))
            summ[r['Ensembl_prot'].split('.')[0]] = r
    n = 0
    with open(f'{OUT}/HUMAN_MANE.faa.tmp', 'w') as out:
        for name, seq in read_fasta(gzip.open(f'{DATA}/mane/MANE.GRCh38.v1.5.ensembl_protein.faa.gz', 'rt')):
            r = summ[name.split()[0].split('.')[0]]
            if r['MANE_status'] != 'MANE Select':
                continue
            out.write(f'>HUMAN|{r["symbol"]}|{r["Ensembl_Gene"].split(".")[0]}|{name.split()[0].split(".")[0]}\n{seq}\n')
            n += 1
    os.replace(f'{OUT}/HUMAN_MANE.faa.tmp', f'{OUT}/HUMAN_MANE.faa')
    print('human MANE Select proteins', n, flush=True)
    if n < 19000:
        raise SystemExit('too few MANE Select proteins')


if __name__ == '__main__':
    main()
