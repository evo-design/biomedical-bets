#!/usr/bin/env python3
"""Reciprocal-best-hit orthologs (DIAMOND) and pairwise alignment to human MANE coordinates, for the gene set.

RBH: the best forward hit s of human gene g (highest bitscore) whose best reverse hit is g.
Alignment: Biopython PairwiseAligner, global with free end gaps, BLOSUM62, gap open -10, extend -0.5.
Output DATA/work/aln/gene_set_alignments.tsv.gz, one row per gene x proteome:
  gene, tag, sp_symbol, sp_geneid, sp_protein, pident, bits, status (rbh / no_hit / not_rbh(...) / too_long),
  aln (species residue at each human position, '-' for a gap), win (per position 0-9 code: identity in a +-7 window,
  floor(10 x identity), capped at 9).
Proteins longer than 6,000 aa are skipped.
Usage: 03_align_orthologs.py <n_processes>
"""
import glob, gzip, os, sys
from multiprocessing import Pool
import pandas as pd
from Bio import Align
from Bio.Align import substitution_matrices

A = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.environ.get('BB_DATA', 'data'), 'mammal-carried-missense')
W = f'{DATA}/work'
MAXLEN = 6000
OK = set('ARNDCQEGHILKMFPSTWYVBZX*')
COLS = 'q s pid len qlen slen ev bits qs qe ss se'.split()


def read_fasta(fp):
    name, seq = None, []
    for line in open(fp):
        line = line.rstrip()
        if line.startswith('>'):
            if name:
                yield name, ''.join(seq)
            name, seq = line[1:], []
        else:
            seq.append(line)
    if name:
        yield name, ''.join(seq)


def fields(sid):
    f = sid.split('|')[1:4]
    return f + ['NA'] * (3 - len(f))


def make_aligner():
    a = Align.PairwiseAligner()
    a.substitution_matrix = substitution_matrices.load('BLOSUM62')
    a.mode = 'global'
    a.open_gap_score = -10
    a.extend_gap_score = -0.5
    a.end_gap_score = 0
    return a


def project(aln, hseq, sseq):
    out = ['-'] * len(hseq)
    for (hs, he), (ss, se) in zip(*aln.aligned):  # target = human
        for k in range(he - hs):
            out[hs + k] = sseq[ss + k]
    n = len(hseq)
    pi = [0]
    for i in range(n):
        pi.append(pi[-1] + (1 if out[i] == hseq[i] else 0))
    win = []
    for i in range(n):
        lo, hi = max(0, i - 7), min(n, i + 8)
        win.append(str(min(9, int(10 * (pi[hi] - pi[lo]) / (hi - lo)))))
    return ''.join(out), ''.join(win)


HUMAN, ALIGNER = {}, None


def ensure_init():
    global ALIGNER
    if ALIGNER is None:
        for n, s in read_fasta(f'{W}/proteomes/HUMAN_MANE.faa'):
            HUMAN[n.split('|')[1]] = s
        ALIGNER = make_aligner()


def do_species(args):
    tag, genes = args
    ensure_init()
    fwd = pd.read_csv(f'{W}/diamond/{tag}.fwd.tsv', sep='\t', header=None, names=COLS)
    rev = pd.read_csv(f'{W}/diamond/{tag}.rev.tsv', sep='\t', header=None, names=COLS)
    if len(fwd) == 0 or len(rev) == 0:
        raise RuntimeError(f'empty diamond output for {tag}')
    fwd['qg'] = fwd.q.str.split('|').str[1]
    rev['hg'] = rev.s.str.split('|').str[1]
    revbest = rev.sort_values('bits', ascending=False, kind='mergesort').drop_duplicates('q')
    rb = dict(zip(revbest.q, revbest.hg))
    fbest = fwd.sort_values('bits', ascending=False, kind='mergesort').drop_duplicates('qg')
    need = set(fbest[fbest.qg.isin(genes)].s)
    seqs = {}
    for n, s in read_fasta(f'{W}/proteomes/{tag}.collapsed.faa'):
        n = n.split()[0]  # DIAMOND truncates ids at whitespace
        if n in need:
            seqs[n] = s
    fb = {g: r for g, r in zip(fbest.qg, fbest.itertuples())}
    rows, skipped = [], 0
    for g in genes:
        h = HUMAN.get(g)
        if h is None:
            continue
        r = fb.get(g)
        if r is None:
            rows.append((g, tag, 'NA', 'NA', 'NA', 'NA', 'NA', 'no_hit', '', ''))
            continue
        if rb.get(r.s) != g:
            rows.append((g, tag, *fields(r.s), r.pid, r.bits, f'not_rbh({rb.get(r.s)})', '', ''))
            continue
        s = seqs[r.s]
        if len(h) > MAXLEN or len(s) > MAXLEN:
            skipped += 1
            rows.append((g, tag, *fields(r.s), r.pid, r.bits, 'too_long', '', ''))
            continue
        hs_ = ''.join(c if c in OK else 'X' for c in h)
        ss_ = ''.join(c if c in OK else 'X' for c in s)
        aln = ALIGNER.align(hs_, ss_)[0]
        proj, win = project(aln, h, s)
        rows.append((g, tag, *fields(r.s), r.pid, r.bits, 'rbh', proj, win))
    return tag, rows, skipped


def main():
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    genes = [l.strip() for l in open(f'{A}/genes.txt') if l.strip()]
    tags = sorted(os.path.basename(f)[:-8] for f in glob.glob(f'{W}/diamond/*.rev.tsv'))
    expected = [l.split('\t')[0] for l in open(f'{A}/species.tsv').read().splitlines()[1:] if l.strip()]
    if sorted(expected) != tags:
        raise SystemExit(f'DIAMOND outputs missing for: {sorted(set(expected) - set(tags))}')
    print(f'{len(genes)} genes x {len(tags)} proteomes', flush=True)
    os.makedirs(f'{W}/aln', exist_ok=True)
    outp = f'{W}/aln/gene_set_alignments.tsv.gz'
    with gzip.open(outp + '.tmp', 'wt') as out, Pool(nproc) as pool:
        out.write('gene\ttag\tsp_symbol\tsp_geneid\tsp_protein\tpident\tbits\tstatus\taln\twin\n')
        for tag, rows, sk in pool.imap_unordered(do_species, [(t, genes) for t in tags]):
            for r in rows:
                out.write('\t'.join(map(str, r)) + '\n')
            st = pd.Series([r[7].split('(')[0] for r in rows]).value_counts().to_dict()
            print(tag, st, 'too_long', sk, flush=True)
    os.replace(outp + '.tmp', outp)


if __name__ == '__main__':
    main()
