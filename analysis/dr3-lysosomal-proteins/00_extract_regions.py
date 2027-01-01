"""Extract the extended MHC (chr6:28,477,797-33,448,354) and the protein's cis window (gene +/- 1 Mb), GRCh37, from the
GWAS Catalog's submitted (unharmonised) SomaScan pQTL summary statistics of AGES (Gudjonsson et al. 2022) and INTERVAL
(Sun et al. 2018), one file per aptamer.

    python3 00_extract_regions.py study_map.tsv gene_coords_grch37.txt <outdir> <tmpdir> [n_workers]

Plain .tsv files (AGES) are read by HTTP range requests, bisecting on (chromosome, position) (the files are sorted
numerically by chromosome and position); .tsv.gz files (INTERVAL) are downloaded whole to <tmpdir>, checked against the
server's size, streamed, filtered and deleted. Output <outdir>/<protein>__<study>__<accession>.tsv.gz keeps the file's
columns plus 'region' (mhc or cis). Existing outputs are kept. Any download or parse error, or fewer than 1,000 MHC
rows, raises.
"""
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import pandas as pd
import requests

MHC = ('6', 28477797, 33448354)
BASE = 'http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics'


def acc_dir(acc):
    n = int(acc.replace('GCST', ''))
    lo = (n - 1) // 1000 * 1000 + 1
    return f'{BASE}/GCST{lo:08d}-GCST{lo + 999:08d}/{acc}'


def get(url, headers=None, stream=False):
    for i in range(6):
        try:
            r = requests.get(url, headers=headers or {}, timeout=300, stream=stream)
            if r.status_code in (200, 206):
                return r
            print('HTTP', r.status_code, url, flush=True)
        except requests.RequestException as e:
            print('retry', i, url, e, flush=True)
        time.sleep(5 * (i + 1))
    raise RuntimeError(f'failed to GET {url}')


def raw_file(acc):
    html = get(acc_dir(acc) + '/').text
    files = re.findall(r'href="([^"?/][^"]*)"', html)
    cand = [f for f in files if (f.endswith('.tsv') or f.endswith('.tsv.gz')) and 'harmonised' not in f]
    if not cand:
        raise RuntimeError(f'no raw sumstats file for {acc}: {files}')
    cand.sort(key=lambda f: (not f.endswith('.tsv'), f))
    return acc_dir(acc) + '/' + cand[0]


def chrom_key(c):
    c = str(c).upper().replace('CHR', '')
    return {'X': 23, 'Y': 24, 'MT': 25}.get(c, int(c) if c.isdigit() else 99)


class RangeFile:
    def __init__(self, url):
        self.url = url
        h = requests.head(url, timeout=120)
        self.size = int(h.headers['Content-Length'])
        head = get(url, {'Range': 'bytes=0-4095'}).text
        self.header = head.split('\n')[0].split('\t')
        self.ci = self.header.index('chromosome')
        self.pi = self.header.index('base_pair_location')

    def line_after(self, off):
        txt = get(self.url, {'Range': f'bytes={off}-{min(off + 8191, self.size - 1)}'}).text
        if off > 0:
            txt = txt[txt.index('\n') + 1:]
        line = txt.split('\n')[0].split('\t')
        return chrom_key(line[self.ci]), int(line[self.pi])

    def find(self, key):
        lo, hi = 0, self.size - 1
        while hi - lo > 65536:
            mid = (lo + hi) // 2
            if self.line_after(mid) < key:
                lo = mid
            else:
                hi = mid
        return lo

    def region(self, chrom, start, end):
        a = self.find((chrom_key(chrom), start))
        b = min(self.size - 1, self.find((chrom_key(chrom), end)) + 200000)
        txt = get(self.url, {'Range': f'bytes={a}-{b}'}).text
        rows = [r for r in (l.split('\t') for l in txt.split('\n')[1:-1]) if len(r) == len(self.header)]
        df = pd.DataFrame(rows, columns=self.header)
        df = df[(df[self.header[self.ci]].map(chrom_key) == chrom_key(chrom))]
        df[self.header[self.pi]] = df[self.header[self.pi]].astype(int)
        return df[(df[self.header[self.pi]] >= start) & (df[self.header[self.pi]] <= end)]


def download_verified(url, tmpd):
    os.makedirs(tmpd, exist_ok=True)
    size = None
    for i in range(20):
        try:
            size = int(requests.head(url, timeout=120).headers['Content-Length'])
            break
        except Exception as e:  # the EBI server refuses connections intermittently; logged and retried, then raised
            print('HEAD retry', i, url, e, flush=True)
            time.sleep(15 * (i + 1))
    if size is None:
        raise RuntimeError(f'HEAD failed for {url}')
    fn = os.path.join(tmpd, os.path.basename(url))
    for i in range(30):
        subprocess.run(['curl', '-s', '-C', '-', '--retry', '5', '-o', fn, url])
        if os.path.exists(fn) and os.path.getsize(fn) == size:
            return fn
        print('incomplete download', url, os.path.getsize(fn) if os.path.exists(fn) else 0, 'of', size, flush=True)
        time.sleep(10)
    raise RuntimeError(f'could not download {url}')


def stream_regions(url, regions, tmpd):
    fn = download_verified(url, tmpd)
    p = subprocess.Popen(['zcat', fn], stdout=subprocess.PIPE, text=True)
    header = p.stdout.readline().rstrip('\n').split('\t')
    ci, pi = header.index('chromosome'), header.index('base_pair_location')
    out = {k: [] for k in regions}
    n = 0
    for line in p.stdout:
        n += 1
        f = line.rstrip('\n').split('\t')
        c, pos = f[ci].replace('chr', ''), int(f[pi])
        for k, (rc, s, e) in regions.items():
            if c == rc and s <= pos <= e:
                out[k].append(f)
    if p.wait() != 0:
        raise RuntimeError(f'stream failed {url}')
    os.remove(fn)
    if n < 1000000:
        raise RuntimeError(f'suspiciously few lines ({n}) in {url}')
    return {k: pd.DataFrame(v, columns=header) for k, v in out.items()}


def work(row, coords, outdir, tmpd):
    fo = f'{outdir}/{row.protein}__{row.study}__{row.accession}.tsv.gz'
    if os.path.exists(fo):
        return fo, 'exists'
    url = raw_file(row.accession)
    g = coords[row.protein]
    regions = {'mhc': MHC, 'cis': (g[0], max(1, g[1] - 1000000), g[2] + 1000000)}
    if url.endswith('.tsv'):
        rf = RangeFile(url)
        dfs = {k: rf.region(*v) for k, v in regions.items()}
    else:
        dfs = stream_regions(url, regions, tmpd)
    parts = []
    for k, d in dfs.items():
        d = d.copy()
        d['region'] = k
        parts.append(d)
    allr = pd.concat(parts)
    if (allr.region == 'mhc').sum() < 1000:
        raise RuntimeError(f'too few MHC rows for {row.accession}: {(allr.region == "mhc").sum()}')
    allr.to_csv(fo + '.tmp', sep='\t', index=False, compression='gzip')
    os.rename(fo + '.tmp', fo)
    return fo, f'{url} mhc={int((allr.region == "mhc").sum())} cis={int((allr.region == "cis").sum())}'


if __name__ == '__main__':
    sm = pd.read_csv(sys.argv[1], sep='\t')
    coords = {f[0]: (f[1], int(f[2]), int(f[3])) for f in (l.split() for l in open(sys.argv[2]) if l.strip())}
    outdir, tmpd = sys.argv[3], sys.argv[4]
    os.makedirs(outdir, exist_ok=True)
    nw = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    with ThreadPoolExecutor(nw) as ex:
        for f in [ex.submit(work, r, coords, outdir, tmpd) for r in sm.itertuples()]:
            print(*f.result(), flush=True)
