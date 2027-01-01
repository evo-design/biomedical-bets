#!/usr/bin/env python3
"""Select alleles for SpliceAI and write VCF chunks.

Selection: every P/LP allele (the three index alleles excluded) in genes with at least one carried P/LP allele, plus a
random sample (seed 1) of up to 1,500 carried and 1,500 non-carried B/LB alleles in the same genes.
Outputs DATA/work/spliceai/selected.tsv and chunkNN.vcf.
Usage: 05_spliceai_prep.py <n_chunks>
"""
import os, sys
import pandas as pd

A = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.environ.get('BB_DATA', 'data'), 'mammal-carried-missense')
D = f'{DATA}/work/spliceai'
os.makedirs(D, exist_ok=True)
n = int(sys.argv[1]) if len(sys.argv) > 1 else 16

a = pd.read_csv(f'{A}/results/splice_alleles.tsv.gz', sep='\t', dtype={'VariationID': str, 'PositionVCF': str, 'Chromosome': str})
p = a[(a.cls == 'PLP') & ~a.index_allele]
genes = set(p[p.carried].GeneSymbol)
Pl = p[p.GeneSymbol.isin(genes)]
Bl = a[(a.cls == 'BLB') & a.GeneSymbol.isin(genes)]
Bc = Bl[Bl.carried].sample(n=min(1500, int(Bl.carried.sum())), random_state=1)
Bn = Bl[~Bl.carried].sample(n=min(1500, int((~Bl.carried).sum())), random_state=1)
S = pd.concat([Pl, Bc, Bn])
print('genes', len(genes), '; selected', len(S), S.groupby(['cls', 'carried']).size().to_dict())
S = S[(S.ReferenceAlleleVCF.str.len() == 1) & (S.AlternateAlleleVCF.str.len() == 1) & (S.PositionVCF != '-1')].copy()
print('with GRCh38 VCF coordinates', len(S))
S['chrom'] = 'chr' + S.Chromosome
S['posv'] = S.PositionVCF.astype(int)
S = S.sort_values(['chrom', 'posv'])
S[['VariationID', 'GeneSymbol', 'cls', 'carried', 'hgvs_c', 'ref', 'alt', 'blosum', 'junc_dist', 'near_junc', 'chrom',
   'posv', 'ReferenceAlleleVCF', 'AlternateAlleleVCF']].to_csv(f'{D}/selected.tsv', sep='\t', index=False)
fai = [l.split('\t')[0] for l in open(f'{DATA}/hg38/hg38.fa.fai')]
hdr = '##fileformat=VCFv4.2\n' + ''.join(f'##contig=<ID={c}>\n' for c in fai if '_' not in c) + \
      '##INFO=<ID=VID,Number=1,Type=String,Description="ClinVar VariationID">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
rows = [f'{c}\t{q}\t{i}\t{r}\t{al}\t.\t.\tVID={i}\n'
        for c, q, i, r, al in zip(S.chrom, S.posv, S.VariationID, S.ReferenceAlleleVCF, S.AlternateAlleleVCF)]
for k in range(n):
    with open(f'{D}/chunk{k:02d}.vcf', 'w') as fh:
        fh.write(hdr)
        fh.writelines(rows[k::n])
print('wrote', n, 'chunks of about', len(rows) // n, 'variants')
