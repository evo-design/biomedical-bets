"""Nucleotide exon projection for CXCL11 (and other small chemokine genes).

- ref_exons(cds, genomic): split a reference CDS into exons by ordered longest exact matches in its own genomic region,
  then move each ambiguous boundary so that the intron starts with GT/GC and ends with AG where possible.
- project(exons, region): find the best local hit of the longest exon on either strand, then place each exon glocally
  (exon end to end, free overhang in the target) in order. Returns per-exon target coordinates (1-based, region forward
  strand), indels per exon (gap strings such as "-4@q56" = 4 reference bases missing after exon position 56), the codon
  aligned to reference codon 41, the start codon, splice dinucleotides, and the first in-frame stop of the uncorrected
  projected CDS.
"""
from Bio import Align
from Bio.Seq import Seq


def readfa(f):
    d, k = {}, None
    for line in open(f):
        line = line.strip()
        if not line:
            continue
        if line.startswith('>'):
            k = line[1:].split()[0]
            d[k] = []
        elif k:
            d[k].append(line.upper())
    return {k: ''.join(v) for k, v in d.items()}


def rc(s):
    return str(Seq(s).reverse_complement())


def tr(s):
    return str(Seq(s[:len(s) // 3 * 3]).translate())


def ref_exons(cds, gen):
    for g in (gen, rc(gen)):
        ex, pos, i, ok = [], 0, 0, True
        starts = []
        while i < len(cds):
            lo, hi = 8, len(cds) - i
            if g.find(cds[i:i + lo], pos) < 0:
                ok = False
                break
            while lo < hi:
                mid = (lo + hi + 1) // 2
                if g.find(cds[i:i + mid], pos) >= 0:
                    lo = mid
                else:
                    hi = mid - 1
            p = g.find(cds[i:i + lo], pos)
            ex.append(cds[i:i + lo])
            starts.append(p)
            i += lo
            pos = p + lo
        if ok and ''.join(ex) == cds and len(ex) <= 8:
            for k in range(len(ex) - 1):   # shift ambiguous boundaries to GT..AG where possible
                for sh in range(0, 4):
                    e = starts[k] + len(ex[k]) - sh
                    s2 = starts[k + 1] - sh
                    if sh and ex[k][-sh:] != g[s2:s2 + sh]:
                        break
                    if g[e:e + 2] in ('GT', 'GC') and g[s2 - 2:s2] == 'AG':
                        if sh:
                            ex[k + 1] = ex[k][-sh:] + ex[k + 1]
                            ex[k] = ex[k][:-sh]
                            starts[k + 1] -= sh
                        break
            assert ''.join(ex) == cds
            return ex
    raise RuntimeError('could not split CDS into exons')


def _al(mode):
    a = Align.PairwiseAligner()
    a.match_score, a.mismatch_score = 2, -3
    a.open_gap_score, a.extend_gap_score = -6, -1
    if mode == 'local':
        a.mode = 'local'
    else:
        a.mode = 'global'
        a.open_end_deletion_score = 0.0
        a.extend_end_deletion_score = 0.0
    return a


LOC, GLO = _al('local'), _al('glocal')


def place(ex, win):
    al = GLO.align(win, ex)[0]
    tc, qc = al.aligned
    gaps, ins, dels = [], 0, 0
    for k in range(1, len(tc)):
        tg = tc[k][0] - tc[k - 1][1]
        qg = qc[k][0] - qc[k - 1][1]
        if tg:
            ins += tg
            gaps.append(f'+{tg}@q{qc[k][0]}')
        if qg:
            dels += qg
            gaps.append(f'-{qg}@q{qc[k-1][1]}')
    lead, trail = qc[0][0], len(ex) - qc[-1][1]
    if lead:
        gaps.append(f'-{lead}@start')
        dels += lead
    if trail:
        gaps.append(f'-{trail}@end')
        dels += trail
    m = sum(1 for (a0, a1), (b0, b1) in zip(tc, qc) for i in range(a1 - a0) if win[a0 + i] == ex[b0 + i])
    alen = sum(a1 - a0 for a0, a1 in tc)
    qmap = {}
    for (a0, a1), (b0, b1) in zip(tc, qc):
        for i in range(a1 - a0):
            qmap[b0 + i] = a0 + i
    return dict(t0=tc[0][0], t1=tc[-1][1], gaps=gaps, ins=ins, dels=dels, ident=m / max(1, alen), qmap=qmap, score=al.score)


def project(exons, region, codon=41, window=15000):
    big = max(range(len(exons)), key=lambda i: len(exons[i]))
    best = None
    for strand, t in (('+', region), ('-', rc(region))):
        try:
            a = LOC.align(t, exons[big])[0]
        except IndexError:
            continue
        if best is None or a.score > best[0]:
            best = (a.score, strand, a)
    if best is None:
        raise RuntimeError('no local hit for the longest exon')
    sc, strand, a = best
    g = region if strand == '+' else rc(region)
    c = a.aligned[0][0][0]
    w0 = max(0, c - window)
    w1 = min(len(g), c + window)
    win = g[w0:w1]
    placed, cur = [], 0
    for i, ex in enumerate(exons):
        p = place(ex, win[cur:])
        p['t0'] += cur
        p['t1'] += cur
        p['qmap'] = {q: t + cur for q, t in p['qmap'].items()}
        placed.append(p)
        cur = p['t1']
    cds = ''.join(win[p['t0']:p['t1']] for p in placed)
    aa = tr(cds)
    fs = aa.find('*')
    q0 = (codon - 1) * 3
    acc = 0
    cod = 'NA'
    tpos = None
    for i, ex in enumerate(exons):
        if acc <= q0 < acc + len(ex):
            qq = q0 - acc
            p = placed[i]
            if all((qq + j) in p['qmap'] for j in range(3)):
                tt = [p['qmap'][qq + j] for j in range(3)]
                if tt[2] - tt[0] == 2:
                    cod = win[tt[0]:tt[0] + 3]
                    tpos = tt[0]
                else:
                    cod = 'indel'
            else:
                cod = 'gap'
            break
        acc += len(ex)
    splice = []
    for i, p in enumerate(placed):
        if i < len(placed) - 1:
            splice.append('D' + win[p['t1']:p['t1'] + 2])
        if i > 0:
            splice.append('A' + win[p['t0'] - 2:p['t0']])

    def tocoord(t):  # window index -> 1-based region forward coordinate
        x = w0 + t
        return x + 1 if strand == '+' else len(region) - x

    excoords = [(tocoord(p['t0']), tocoord(p['t1'] - 1)) for p in placed]
    return dict(strand=strand, score=sc, exon_coords=excoords, gaps=[p['gaps'] for p in placed],
                per_exon=' '.join(f"e{i+1}:{p['t1']-p['t0']}/{len(exons[i])}(id{p['ident']:.2f}"
                                  f"{';' + ','.join(p['gaps']) if p['gaps'] else ''})" for i, p in enumerate(placed)),
                exon_len_diff=[(p['t1'] - p['t0']) - len(exons[i]) for i, p in enumerate(placed)],
                codon41=cod, codon41_pos=(tocoord(tpos) if tpos is not None else None), start=cds[:3],
                splice=' '.join(splice), first_stop=(fs + 1) if fs >= 0 else None, ref_codons=sum(map(len, exons)) // 3,
                translation=aa, min_ident=min(p['ident'] for p in placed))
