#!/usr/bin/env python3
"""Build the two allele tables: ClinVar missense alleles with their carriage in 59 non-human mammal species.

Carriage: a species carries an allele when its reciprocal-best-hit ortholog has the alternate residue at the human
position, inside a +-7 residue window that is at least 50% identical to human (win code >= 5), and every proteome of
that species that makes a call there agrees on the residue (an assembly with a gap or a low-identity window makes no
call). An allele is carried when at least one species carries it.

1. results/mave_alleles.tsv.gz and results/mave_scored.tsv.gz: TP53, MSH2, MLH1, and PTEN missense SNVs in ClinVar
   (pathogenic or likely pathogenic, conflicting, uncertain significance, benign or likely benign), one row per protein
   change, with carriage, site identity among mammals, and the score in each saturation mutagenesis map (MaveDB). An
   allele scores wild-type-like when it falls on the benign side of the midpoint between the median scores of the
   gene's benign and pathogenic ClinVar alleles in that map.
2. results/splice_alleles.tsv.gz: pathogenic or likely pathogenic (P/LP) and benign or likely benign (B/LB) missense
   SNVs on the MANE Select RefSeq transcript of the 3,369 genes, codon-checked against the MANE mRNA, at residues
   with calls in at least 20 mammal species; with the submitter-text splicing flag (ClinVar submission_summary),
   the distance to the nearest internal exon junction in coding coordinates (MANE Ensembl GTF), BLOSUM62 score,
   and GRCh38 VCF coordinates.
"""
import gzip, hashlib, os, re
import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Align import substitution_matrices

A = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.environ.get('BB_DATA', 'data'), 'mammal-carried-missense')
W = f'{DATA}/work'
R = f'{A}/results'
os.makedirs(R, exist_ok=True)
log = open(f'{R}/alleles_log.txt', 'w')


def P(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    log.write(s + '\n')
    log.flush()


AA3 = dict(Ala='A', Arg='R', Asn='N', Asp='D', Cys='C', Gln='Q', Glu='E', Gly='G', His='H', Ile='I', Leu='L', Lys='K',
           Met='M', Phe='F', Pro='P', Ser='S', Thr='T', Trp='W', Tyr='Y', Val='V')
B62 = substitution_matrices.load('BLOSUM62')
CODON = {}
_aas = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
_k = 0
for x in 'TCAG':
    for y in 'TCAG':
        for z in 'TCAG':
            CODON[x + y + z] = _aas[_k]
            _k += 1
MAVE_GENES = ['TP53', 'MSH2', 'MLH1', 'PTEN']
ASSAYS = {'TP53': ['urn:mavedb:00000068-b-1', 'urn:mavedb:00001234-0-1'], 'MSH2': ['urn:mavedb:00000050-a-1'],
          'MLH1': ['urn:mavedb:00001218-a-1'], 'PTEN': ['urn:mavedb:00000054-a-1']}
# index alleles of the splicing hypothesis; excluded from the splicing tests
INDEX = {('MSH2', 'c.2320A>G'), ('MSH2', 'c.1979A>G'), ('MLH1', 'c.842C>T')}


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


genes = [l.strip() for l in open(f'{A}/genes.txt') if l.strip()]
gset = set(genes)
sp = pd.read_csv(f'{A}/species.tsv', sep='\t')
t2s = dict(zip(sp.tag, sp.species))
s2grp = dict(zip(sp.species, sp.group))
P('gene set', len(genes), '; mammal proteomes', len(sp), 'species', sp.species.nunique())

# ---------------- human MANE Select proteins ----------------
mane = {}
for rec in SeqIO.parse(f'{W}/proteomes/HUMAN_MANE.faa', 'fasta'):
    mane[rec.id.split('|')[1]] = str(rec.seq)

# ---------------- ClinVar variant_summary (one pass) ----------------
cols = ['VariationID', 'Type', 'Name', 'GeneSymbol', 'ClinicalSignificance', 'ReviewStatus', 'Assembly', 'Chromosome',
        'PositionVCF', 'ReferenceAlleleVCF', 'AlternateAlleleVCF', 'NumberSubmitters']
parts = []
for ch in pd.read_csv(f'{DATA}/clinvar/variant_summary.txt.gz', sep='\t', usecols=cols, dtype=str, chunksize=400000):
    parts.append(ch[(ch.Assembly == 'GRCh38') & (ch.Type == 'single nucleotide variant') & ch.GeneSymbol.isin(gset)])
cv0 = pd.concat(parts, ignore_index=True)
P('ClinVar GRCh38 SNV rows in the gene set', len(cv0))

# ================= 1. four genes with saturation mutagenesis maps =================
cv = cv0[cv0.GeneSymbol.isin(MAVE_GENES)].copy()
pm = cv.Name.str.extract(r'\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)')
cv['ref'] = pm[0].map(AA3)
cv['alt'] = pm[2].map(AA3)
cv['pos'] = pd.to_numeric(pm[1])
cv = cv.dropna(subset=['ref', 'alt', 'pos']).copy()
cv['pos'] = cv.pos.astype(int)


def cls4(s):
    s = s.lower()
    if 'conflicting' in s:
        return 'CONF'
    if s in ('pathogenic', 'likely pathogenic', 'pathogenic/likely pathogenic'):
        return 'PLP'
    if s in ('benign', 'likely benign', 'benign/likely benign'):
        return 'BLB'
    if 'uncertain' in s:
        return 'VUS'
    return 'other'


cv['cls'] = [cls4(s) for s in cv.ClinicalSignificance]
P('four-gene missense SNV rows by class', cv.cls.value_counts().to_dict())
cv = cv[cv.cls != 'other'].drop_duplicates(['GeneSymbol', 'pos', 'alt']).copy()
ok = [p <= len(mane[g]) and mane[g][p - 1] == r for g, p, r in zip(cv.GeneSymbol, cv.pos, cv.ref)]
P('one row per protein change', len(cv), '; MANE reference residue matches', int(np.sum(ok)))
cv = cv[ok].copy()
# ================= 2. P/LP and B/LB missense in the gene set (splicing): parse =================
ms = pd.read_csv(f'{DATA}/mane/MANE.GRCh38.v1.5.summary.txt.gz', sep='\t', dtype=str)
ms = ms[ms.MANE_status == 'MANE Select']
nm_of = {g: nm.split('.')[0] for g, nm in zip(ms.symbol, ms.RefSeq_nuc)}
mrna = {}
for rec in SeqIO.parse(gzip.open(f'{DATA}/mane/MANE.GRCh38.v1.5.refseq_rna.gbff.gz', 'rt'), 'genbank'):
    cds = [f for f in rec.features if f.type == 'CDS']
    if len(cds) != 1:
        continue
    mrna[rec.id.split('.')[0]] = (str(rec.seq).upper(), int(cds[0].location.start), int(cds[0].location.end))
P('MANE mRNA records parsed', len(mrna))
if len(mrna) < 15000:
    raise SystemExit('too few MANE mRNA records parsed')

sv = cv0.copy()
m = sv.Name.str.extract(r'^(NM_\d+)\.\d+\([^)]*\):c\.(\d+)([ACGT])>([ACGT]) \(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)$')
sv = sv.assign(nm=m[0], cpos=pd.to_numeric(m[1]), nref=m[2], nalt=m[3], ref=m[4].map(AA3), pos=pd.to_numeric(m[5]),
               alt=m[6].map(AA3), hgvs_c='c.' + m[1] + m[2] + '>' + m[3])
sv = sv.dropna(subset=['nm', 'cpos', 'ref', 'alt']).copy()
cs = sv.ClinicalSignificance.str.lower()
sv['cls'] = np.select([cs.isin(['pathogenic', 'likely pathogenic', 'pathogenic/likely pathogenic']),
                       cs.isin(['benign', 'likely benign', 'benign/likely benign'])], ['PLP', 'BLB'], 'other')
sv = sv[sv.cls != 'other'].drop_duplicates(['GeneSymbol', 'cpos', 'nalt']).copy()
sv['cpos'] = sv.cpos.astype(int)
sv['pos'] = sv.pos.astype(int)
P('P/LP and B/LB missense SNVs', len(sv), sv.cls.value_counts().to_dict())
sv = sv[[nm_of.get(g) == n for g, n in zip(sv.GeneSymbol, sv.nm)]].copy()
P('  on the MANE Select RefSeq transcript', len(sv))
keep = []
for n, c, r, a, ra, aa, p in zip(sv.nm, sv.cpos, sv.nref, sv.nalt, sv.ref, sv.alt, sv.pos):
    if n not in mrna:
        keep.append(False)
        continue
    s, c0, ce = mrna[n]
    i = c0 + c - 1
    good = i < ce and s[i] == r and (c - 1) // 3 + 1 == p
    if good:
        f0 = c0 + 3 * (p - 1)
        cod = s[f0:f0 + 3]
        mc = cod[:i - f0] + a + cod[i - f0 + 1:]
        good = CODON.get(cod) == ra and CODON.get(mc) == aa
    keep.append(good)
sv['seq_ok'] = keep
P('  nucleotide and codon check passed', int(sv.seq_ok.sum()), 'failed', int((~sv.seq_ok).sum()))
if sv.seq_ok.sum() < 0.8 * len(sv):
    raise SystemExit('too many sequence-check failures')
sv = sv[sv.seq_ok].copy()
# ---------------- species residues (gene, pos) -> species -> set of residues ----------------
need = {}
for g, p in list(zip(cv.GeneSymbol, cv.pos)) + list(zip(sv.GeneSymbol, sv.pos)):
    need.setdefault(g, set()).add(int(p))
calls = {}
nrows = 0
with gzip.open(f'{W}/aln/gene_set_alignments.tsv.gz', 'rt') as fh:
    hdr = fh.readline().rstrip('\n').split('\t')
    ix = {c: i for i, c in enumerate(hdr)}
    for line in fh:
        f = line.rstrip('\n').split('\t')
        if f[ix['status']] != 'rbh' or f[ix['tag']] not in t2s or f[ix['gene']] not in need:
            continue
        nrows += 1
        g, s = f[ix['gene']], t2s[f[ix['tag']]]
        aln, win = f[ix['aln']], f[ix['win']]
        for p in need[g]:
            if p > len(aln):
                continue
            c, w = aln[p - 1], win[p - 1]
            if c != '-' and int(w) >= 5:
                calls.setdefault((g, p), {}).setdefault(s, set()).add(c)
P('ortholog alignments used', nrows, '; needed residue positions with calls', len(calls))


def site(g, p, ref, alt):
    sc = {s: next(iter(rs)) for s, rs in calls.get((g, p), {}).items() if len(rs) == 1}
    carriers = sorted(s for s, x in sc.items() if x == alt)
    ident = np.mean([x == ref for x in sc.values()]) if sc else np.nan
    return carriers, len(sc), ident


# ================= 1. continued: carriage and map scores =================
info = [site(g, p, r, a) for g, p, r, a in zip(cv.GeneSymbol, cv.pos, cv.ref, cv.alt)]
cv['carriers'] = [';'.join(x[0]) for x in info]
cv['n_mammal_calls'] = [x[1] for x in info]
cv['site_identity'] = [x[2] for x in info]
cv['n_groups_carrying'] = [len(set(s2grp[s] for s in x[0])) for x in info]
cv['carried'] = cv.carriers != ''
cv['blosum'] = [B62[r][a] for r, a in zip(cv.ref, cv.alt)]
cv.to_csv(f'{R}/mave_alleles.tsv.gz', sep='\t', index=False, compression={'method': 'gzip', 'mtime': 0})
P('four-gene alleles x class x carried:\n' + pd.crosstab([cv.GeneSymbol, cv.cls], cv.carried).to_string())


def mave(urn):
    d = pd.read_csv(f'{DATA}/mavedb/{urn}.csv', low_memory=False)
    m = d.hgvs_pro.astype(str).str.extract(r'^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$')
    d = d.assign(r=m[0].map(AA3), p=pd.to_numeric(m[1]), a=m[2].map(AA3)).dropna(subset=['r', 'p', 'a'])
    d = d[pd.to_numeric(d.score, errors='coerce').notna()].copy()
    d['score'] = d.score.astype(float)
    d['p'] = d.p.astype(int)
    return d.groupby(['p', 'a']).score.mean().to_dict()


rows = []
for g, urns in ASSAYS.items():
    for u in urns:
        S = mave(u)
        x = cv[cv.GeneSymbol == g].copy()
        x['score'] = [S.get((p, a), np.nan) for p, a in zip(x.pos, x.alt)]
        mb = x.loc[x.cls == 'BLB', 'score'].median()
        mp = x.loc[x.cls == 'PLP', 'score'].median()
        mid = (mb + mp) / 2
        x['wt_like'] = np.where(x.score.isna(), np.nan, ((x.score - mid) * np.sign(mb - mp) > 0).astype(float))
        x['assay'] = u.split(':')[-1]
        x['median_blb'], x['median_plp'], x['midpoint'] = mb, mp, mid
        P(f'{g} {u}: scored {int(x.score.notna().sum())}; median B/LB {mb:.3f}, P/LP {mp:.3f}, midpoint {mid:.3f}')
        rows.append(x)
pd.concat(rows, ignore_index=True).to_csv(f'{R}/mave_scored.tsv.gz', sep='\t', index=False, compression={'method': 'gzip', 'mtime': 0})

# ================= 2. continued: carriage, junctions, submitter text =================
info = [site(g, p, r, a) for g, p, r, a in zip(sv.GeneSymbol, sv.pos, sv.ref, sv.alt)]
sv['carriers'] = [';'.join(x[0]) for x in info]
sv['n_mammal_calls'] = [x[1] for x in info]
sv['n_carriers'] = [len(x[0]) for x in info]
sv['carried'] = sv.carriers != ''
sv['blosum'] = [B62[r][a] for r, a in zip(sv.ref, sv.alt)]
sv['index_allele'] = [(g, h) in INDEX for g, h in zip(sv.GeneSymbol, sv.hgvs_c)]
sv = sv[sv.n_mammal_calls >= 20].copy()
P('alleles with calls in >=20 mammal species', len(sv), pd.crosstab(sv.cls, sv.carried).to_dict())

# exon junctions in coding coordinates (MANE Select CDS segments of the Ensembl GTF)
seg = {}
with gzip.open(f'{DATA}/mane/MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz', 'rt') as fh:
    for line in fh:
        if line.startswith('#'):
            continue
        f = line.split('\t')
        if f[2] != 'CDS' or 'MANE_Select' not in f[8]:
            continue
        g = re.search(r'gene_name "([^"]+)"', f[8]).group(1)
        seg.setdefault(g, []).append((int(f[3]), int(f[4]), f[6]))
junc = {}
for g, s in seg.items():
    s = sorted(s, key=lambda x: x[0], reverse=(s[0][2] == '-'))
    junc[g] = np.cumsum([e - b + 1 for b, e, _ in s])[:-1]


def jd(g, c):
    J = junc.get(g)
    if J is None or len(J) == 0:
        return np.nan
    return float(min(np.min(np.abs(c - J)), np.min(np.abs(c - (J + 1)))))


sv['junc_dist'] = [jd(g, c) for g, c in zip(sv.GeneSymbol, sv.cpos)]
sv['near_junc'] = sv.junc_dist <= 2
P('junction distance available for', int(sv.junc_dist.notna().sum()), 'of', len(sv))

# submitter text: aberrant splicing stated (non-negated sentence)
POS = re.compile(r'(abnormal|aberrant|altered|defective) (mrna |rna )?splicing|exon skipping|skipping of (coding )?exon|'
                 r'in-frame (partial )?deletion of (coding )?exon|splicing defect', re.I)
NEG = re.compile(r'\b(no|not|without|did not|does not)\b|normal splicing', re.I)
BOIL = re.compile(r'relatively common cause', re.I)
vids = set(sv.VariationID)
spl, nsub = {}, {}
with gzip.open(f'{DATA}/clinvar/submission_summary.txt.gz', 'rt', errors='replace') as fh:
    for line in fh:
        if line.startswith('#'):
            continue
        f = line.rstrip('\n').split('\t')
        if f[0] not in vids:
            continue
        nsub[f[0]] = nsub.get(f[0], 0) + 1
        d = f[3]
        if d == '-' or not POS.search(d):
            continue
        # keep every matching sentence of every submission (in file order, without repeats), so that the kind of
        # evidence can be judged from all of them
        for sent in re.split(r'(?<=[.;])\s+', d):
            if POS.search(sent) and not NEG.search(sent) and sent[:300] not in spl.get(f[0], []):
                spl.setdefault(f[0], []).append(sent[:300])
sv['n_submissions'] = sv.VariationID.map(nsub).fillna(0).astype(int)
sv['splice_doc'] = sv.VariationID.isin(spl)
sv['splice_sentence'] = [' || '.join(spl.get(v, [])) for v in sv.VariationID]
# generic only: every matching sentence is the generic consensus-splice-site sentence
sv['splice_boilerplate'] = [bool(spl.get(v)) and all(BOIL.search(x) for x in spl[v]) for v in sv.VariationID]
P('submission rows matched for', len(nsub), 'of', len(vids), 'alleles; splicing stated for', len(spl))
sv['key'] = 'chr' + sv.Chromosome + ':' + sv.PositionVCF + ':' + sv.ReferenceAlleleVCF + ':' + sv.AlternateAlleleVCF
sv.drop(columns=['seq_ok']).to_csv(f'{R}/splice_alleles.tsv.gz', sep='\t', index=False, compression={'method': 'gzip', 'mtime': 0})

with open(f'{R}/input_sha256.tsv', 'w') as out:
    out.write('file\tsha256\n')
    for f in ['clinvar/variant_summary.txt.gz', 'clinvar/submission_summary.txt.gz',
              'mane/MANE.GRCh38.v1.5.summary.txt.gz', 'mane/MANE.GRCh38.v1.5.ensembl_protein.faa.gz',
              'mane/MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz', 'mane/MANE.GRCh38.v1.5.refseq_rna.gbff.gz'] + \
             [f'mavedb/{u}.csv' for us in ASSAYS.values() for u in us]:
        out.write(f'{f}\t{sha(f"{DATA}/{f}")}\n')
P('done')
