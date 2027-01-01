"""Shared helpers for analysis/dr13-ra-pleiotropy: paths, SNP and endpoint definitions, a chain-file liftover, a fast
1000 Genomes VCF reader and HLA-DRB1/DQB1 allele dosages.

Every input lives under DL = $BB_DATA/dr13-ra-pleiotropy (fetched by fetch_data.sh); small result tables go to
analysis/dr13-ra-pleiotropy/results/.
"""
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "dr13-ra-pleiotropy"
DL = DATA / SLUG
RES = HERE / "results"
RES.mkdir(exist_ok=True)

PALINDROMIC = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}
MIN_MARKER_FREQ = 0.01   # HLA allele frequency among typed European samples
MIN_SNP_AF = 0.005       # SNP minor allele frequency in the 503 European samples
TAG_R2 = 0.9             # best tag r^2 needed for an allele to enter the across-allele comparison

# The three SNPs read in every cohort: (GRCh37, GRCh38, other allele, counted allele, HLA allele it is compared with)
SNPS = {
    "rs7451882": dict(pos37=32580692, pos38=32612915, ref="T", alt="G", allele="DRB1*13:02"),
    "rs116067873": dict(pos37=32569953, pos38=32602176, ref="C", alt="T", allele="DRB1*13:01"),
    "rs13207893": dict(pos37=32586922, pos38=32619145, ref="T", alt="C", allele="DRB1*13:02"),
}

# FinnGen release 12 endpoints and Pan-UK Biobank phecodes, with the display name used in tables and the figure
FINNGEN = {
    "M13_RHEUMA": "Rheumatoid arthritis",
    "RHEUMA_SEROPOS_STRICT": "Seropositive RA",
    "RHEUMA_SERONEG": "Seronegative RA",
    "K11_UC_STRICT2": "Ulcerative colitis",
    "L12_PSORIASIS": "Psoriasis",
    "J10_ASTHMA_EXMORE": "Asthma",
    "M13_GOUT": "Gout",
    "L12_HIDRADENITISSUP": "Hidradenitis suppurativa",
    "I9_PERICARD": "Pericarditis",
    "I9_CHD": "Coronary heart disease",
    "I9_MI_STRICT": "Myocardial infarction",
}
PANUKB = {
    "714.1": "Rheumatoid arthritis",
    "555.2": "Ulcerative colitis",
    "696.4": "Psoriasis",
    "274.1": "Gout",
    "705.3": "Hidradenitis suppurativa",
    "420.2": "Pericarditis",
    "411": "Ischaemic heart disease",
    "411.2": "Myocardial infarction",
    "411.4": "Coronary atherosclerosis",
}


def dump(obj, path):
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=1, sort_keys=True, default=lambda x: x.item() if hasattr(x, "item") else str(x))
        fh.write("\n")


# ----------------------------------------------------------------------------------------------- liftover (hg19 -> hg38)
class ChainLift:
    """Minimal UCSC chain liftover for single positions on one chromosome (the highest-scoring chain wins, as in
    the UCSC tools). Positions are 1-based; returns -1 when the best chain maps off the chromosome or the position is
    unmapped."""

    def __init__(self, chain_gz, chrom="chr6"):
        self.chains = []
        cur = None
        with gzip.open(chain_gz, "rt") as fh:
            for line in fh:
                f = line.split()
                if not f:
                    continue
                if f[0] == "chain":
                    score, tname, tsize, tstrand, tstart, tend, qname, qsize, qstrand, qstart, qend = f[1:12]
                    cur = None
                    if tname != chrom:
                        continue
                    cur = {"score": float(score), "qname": qname, "qsize": int(qsize), "qstrand": qstrand,
                           "t": int(tstart), "q": int(qstart), "ts": [], "qs": [], "size": []}
                    self.chains.append(cur)
                elif cur is not None:
                    size = int(f[0])
                    cur["ts"].append(cur["t"]); cur["qs"].append(cur["q"]); cur["size"].append(size)
                    if len(f) == 3:
                        cur["t"] += size + int(f[1]); cur["q"] += size + int(f[2])
        for c in self.chains:
            c["ts"] = np.array(c["ts"]); c["qs"] = np.array(c["qs"]); c["size"] = np.array(c["size"])
        self.chains.sort(key=lambda c: -c["score"])
        self.chrom = chrom

    def convert(self, pos1):
        pos1 = np.asarray(pos1, dtype=np.int64)
        p0 = pos1 - 1
        out = np.full(len(p0), -1, dtype=np.int64)
        done = np.zeros(len(p0), dtype=bool)
        for c in self.chains:  # highest score first
            i = np.searchsorted(c["ts"], p0, side="right") - 1
            ok = (i >= 0) & ~done
            ii = np.clip(i, 0, None)
            ok &= p0 < c["ts"][ii] + c["size"][ii]
            if not ok.any():
                continue
            q0 = c["qs"][ii] + (p0 - c["ts"][ii])
            if c["qstrand"] == "-":
                q0 = c["qsize"] - 1 - q0
            hit = ok & (c["qname"] == self.chrom)
            out[hit] = q0[hit] + 1
            done |= ok
        return out


# ------------------------------------------------------------------------------------------- 1000 Genomes genotypes
def european_samples():
    """European 1000 Genomes samples with HLA types, in panel order, and the HLA type table."""
    panel = pd.read_csv(DL / "kg" / "panel.txt", sep="\t")
    hla = pd.read_csv(DL / "kg" / "hla_types.txt", sep="\t", dtype=str).set_index("Sample ID")
    eur = [s for s in panel.loc[panel["super_pop"] == "EUR", "sample"] if s in hla.index]
    return eur, hla


def read_vcf(samples):
    """One pass over the 1000 Genomes MHC extract. Returns pos37, ref, alt, ID (biallelic SNPs with minor allele
    frequency of at least MIN_SNP_AF in `samples`) and the alt-allele dosage matrix (SNPs x samples, columns in
    `samples` order)."""
    pos, ref, alt, ids, rows = [], [], [], [], []
    with gzip.open(DL / "kg" / "chr6_mhc.vcf.gz", "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                vcf_samples = line.rstrip("\n").split("\t")[9:]
                n = len(vcf_samples)
                col = {s: i for i, s in enumerate(vcf_samples)}
                missing = [s for s in samples if s not in col]
                if missing:
                    raise ValueError(f"{len(missing)} samples not in the VCF, e.g. {missing[:3]}")
                idx = np.array([col[s] for s in samples])
                continue
            f = line.split("\t", 9)
            r, a = f[3], f[4]
            if len(r) != 1 or len(a) != 1 or r not in "ACGT" or a not in "ACGT" or f[8] != "GT":
                continue
            b = np.frombuffer(f[9].encode(), dtype=np.uint8)
            if len(b) != 4 * n:
                raise ValueError(f"unexpected genotype field length at {f[1]}")
            d = (b[0::4] - 48) + (b[2::4] - 48)
            pos.append(int(f[1])); ref.append(r); alt.append(a); ids.append(f[2]); rows.append(d[idx].astype(np.int8))
    G = np.vstack(rows).astype(float)
    af = G.mean(1) / 2
    keep = np.minimum(af, 1 - af) >= MIN_SNP_AF
    return np.array(pos)[keep], np.array(ref)[keep], np.array(alt)[keep], np.array(ids)[keep], G[keep]


def two_field(a):
    """'13:02:01' or '*13:02' -> '13:02'; missing types -> None."""
    a = str(a).replace("*", "").strip()
    if a in ("None", "nan", ""):
        return None
    f = a.split("/")[0].split(":")
    return f[0] + ":" + "".join(ch for ch in f[1] if ch.isdigit()) if len(f) > 1 else None


def class2_alleles(samples, hla):
    """Dosages of HLA-DRB1 and HLA-DQB1 two-field alleles with frequency >= MIN_MARKER_FREQ among samples typed at
    that locus. Samples without both types at a locus get NaN for that locus's alleles."""
    M, info = {}, {}
    for loc in ["DRB1", "DQB1"]:
        a1 = [two_field(hla.at[s, f"HLA-{loc} 1"]) for s in samples]
        a2 = [two_field(hla.at[s, f"HLA-{loc} 2"]) for s in samples]
        typed = np.array([(x is not None) and (y is not None) for x, y in zip(a1, a2)])
        if (~typed).any():
            print(f"{loc}: {int((~typed).sum())} of {len(samples)} samples lack a two-field type and are left out "
                  f"of this locus's allele correlations", flush=True)
        for al in sorted(set(a for a in a1 + a2 if a)):
            d = np.array([(x == al) + (y == al) for x, y in zip(a1, a2)], dtype=float)
            d[~typed] = np.nan
            if np.nanmean(d) / 2 >= MIN_MARKER_FREQ:
                M[f"{loc}*{al}"] = d
                info[f"{loc}*{al}"] = dict(freq=float(np.nanmean(d) / 2), n_typed=int(typed.sum()))
    return M, info


def corr_with(G, d):
    """Pearson r of every SNP (rows of G) with dosage d over the samples where d is not NaN."""
    ok = ~np.isnan(d)
    Gk = G[:, ok]
    Gk = Gk - Gk.mean(1, keepdims=True)
    dc = d[ok] - d[ok].mean()
    return (Gk @ dc) / (np.sqrt((Gk ** 2).sum(1)) * np.sqrt((dc ** 2).sum()) + 1e-12)
