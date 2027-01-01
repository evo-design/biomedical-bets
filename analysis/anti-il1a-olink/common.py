"""Shared helpers for analysis/anti-il1a-olink: paths, a chain-file liftover, a fast 1000 Genomes VCF reader, HLA
marker dosages, summary-statistic loaders and allele alignment.

Every input lives under DL = $BB_DATA/anti-il1a-olink (fetched by fetch_data.sh). Intermediate LD matrices go to DL/ld;
small result tables go to analysis/anti-il1a-olink/results/.
"""
import gzip
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "anti-il1a-olink"
DL = DATA / SLUG
LD = DL / "ld"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

PALINDROMIC = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}
# xMHC window of the 1000 Genomes extract (GRCh37) and the IL1A cis window (+/- about 0.5 Mb) in both builds
MHC37 = (28_477_797, 33_448_354)
CIS38 = (112_273_900, 113_284_600)
CIS37 = (113_031_500, 114_042_200)
EUR_TAG_R2 = 0.8      # 1000 Genomes EUR r^2 with DRB1*13:02 for a SNP to count as a tag
AFR_TAG_R2 = 0.5      # continental African r^2 threshold (lower than EUR because linkage is weaker in African genomes)
MIN_MARKER_FREQ = 0.01
MIN_SNP_AF = 0.005
AFR_POPS = ["YRI", "LWK", "GWD", "MSL", "ESN"]


def dump(obj, path):
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=1, sort_keys=True, default=lambda x: x.item() if hasattr(x, "item") else str(x))
        fh.write("\n")


# ----------------------------------------------------------------------------------------------- liftover (hg19 -> hg38)
class ChainLift:
    """Minimal UCSC chain liftover for single positions on one chromosome (the highest-scoring chain wins, as in
    the UCSC and pyliftover tools). Positions are 1-based; returns -1 when the best chain maps off the chromosome or
    the position is unmapped."""

    def __init__(self, chain_gz, chrom="chr6", lo=None, hi=None):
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
                    if tname != chrom or (lo is not None and int(tend) < lo) or (hi is not None and int(tstart) > hi):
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
def read_panel_and_hla():
    panel = pd.read_csv(DL / "kg" / "panel.txt", sep="\t")
    hla = pd.read_csv(DL / "kg" / "hla_types.txt", sep="\t", dtype=str).set_index("Sample ID")
    return panel, hla


def read_vcf(sample_sets):
    """One pass over the 1000 Genomes MHC extract. sample_sets: dict name -> set of sample IDs (only samples with HLA
    types are kept). Returns pos37, ref, alt arrays (biallelic SNPs) and per set (sample list, int8 dosage matrix)."""
    _, hla = read_panel_and_hla()
    pos, ref, alt, rows = [], [], [], []
    with gzip.open(DL / "kg" / "chr6_mhc.vcf.gz", "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samp = line.rstrip("\n").split("\t")[9:]
                n = len(samp)
                idx = {k: np.array([i for i, s in enumerate(samp) if s in v and s in hla.index]) for k, v in sample_sets.items()}
                names = {k: [samp[i] for i in idx[k]] for k in sample_sets}
                continue
            f = line.split("\t", 9)
            r, a = f[3], f[4]
            if len(r) != 1 or len(a) != 1 or r not in "ACGT" or a not in "ACGT" or f[8] != "GT":
                continue
            b = np.frombuffer(f[9].encode(), dtype=np.uint8)
            if len(b) != 4 * n:
                raise ValueError(f"unexpected genotype field length at {f[1]}")
            d = (b[0::4] - 48) + (b[2::4] - 48)
            pos.append(int(f[1])); ref.append(r); alt.append(a); rows.append(d.astype(np.int8))
    G = np.vstack(rows)
    out = {}
    for k in sample_sets:
        g = G[:, idx[k]].astype(np.float32)
        af = g.mean(1) / 2
        keep = (af >= MIN_SNP_AF) & (af <= 1 - MIN_SNP_AF)
        out[k] = {"samples": names[k], "pos37": np.array(pos)[keep], "ref": np.array(ref)[keep],
                  "alt": np.array(alt)[keep], "G": g[keep]}
    return out


def two_field(a):
    if not isinstance(a, str) or not a.strip():
        return None
    p = a.strip().replace("*", "").split(":")
    return p[0] + ":" + p[1] if len(p) >= 2 and p[1] else None


def hla_markers(samples, min_freq=MIN_MARKER_FREQ):
    """Dosages of 2-field alleles and 1-field groups at HLA-A, -B, -C, -DQB1 and -DRB1. Samples with a missing type
    count as non-carriers of every allele of that locus (a warning is printed)."""
    _, hla = read_panel_and_hla()
    hl = hla.reindex(samples)
    loci = {"A": "HLA-A", "B": "HLA-B", "C": "HLA-C", "DQB1": "HLA-DQB1", "DRB1": "HLA-DRB1"}
    M = {}
    for loc, col in loci.items():
        a1 = hl[f"{col} 1"].map(two_field); a2 = hl[f"{col} 2"].map(two_field)
        miss = int((a1.isna() | a2.isna()).sum())
        if miss:
            print(f"WARNING {loc}: {miss} samples with a missing 2-field type (counted as non-carriers)", flush=True)
        for al in sorted(set(a1.dropna()) | set(a2.dropna())):
            d = ((a1 == al).astype(float) + (a2 == al).astype(float)).values
            if min_freq <= d.mean() / 2 <= 1 - min_freq:
                M[f"{loc}*{al}"] = d
        g1 = a1.map(lambda x: x.split(":")[0] if isinstance(x, str) else None)
        g2 = a2.map(lambda x: x.split(":")[0] if isinstance(x, str) else None)
        for gr in sorted(set(g1.dropna()) | set(g2.dropna())):
            d = ((g1 == gr).astype(float) + (g2 == gr).astype(float)).values
            if min_freq <= d.mean() / 2 <= 1 - min_freq and f"{loc}*{gr}" not in M:
                M[f"{loc}*{gr}(1f)"] = d
    return M


def dqb1_residue_map(position=71):
    """Residue at a mature-protein position of HLA-DQB1 for every two-field allele, read from the IPD-IMGT/HLA protein
    alignment DL/imgt/DQB1_prot.txt ('-' = same as the reference row, '*' = not sequenced, '.' = gap). Returns
    ({two-field allele: residue}, reference residue); two-field alleles whose members disagree or are not sequenced
    at the position are left out (with a warning)."""
    lines = (DL / "imgt" / "DQB1_prot.txt").read_text().splitlines()
    blocks = [i for i, l in enumerate(lines) if l.startswith(" Prot")]
    starts = [int(lines[i].split()[1]) for i in blocks]
    b = max(j for j, st in enumerate(starts) if 1 <= st <= position)
    c0 = lines[blocks[b] + 1].index("|")
    end = blocks[b + 1] if b + 1 < len(blocks) else len(lines)
    rows = [l for l in lines[blocks[b] + 2:end] if l.startswith(" DQB1*")]
    ref, p, col = rows[0], starts[b], c0
    while True:  # walk the reference row; spaces separate groups of ten and '.' columns are insertions (not numbered)
        if ref[col] in " .":
            col += 1
            continue
        if p == position:
            break
        p += 1
        col += 1
    ref_res = ref[col]
    seen = {}
    for l in rows:
        name = l.split()[0]
        c = l[col] if len(l) > col else "*"
        seen.setdefault(":".join(name.split("*")[1].split(":")[:2]), set()).add(ref_res if c == "-" else c)
    out = {}
    for k, v in seen.items():
        v = {x for x in v if x.isalpha()}
        if len(v) == 1:
            out[k] = v.pop()
        elif len(v) > 1:
            print(f"WARNING DQB1*{k}: residues {sorted(v)} at position {position} (left out)", flush=True)
    return out, ref_res


def dqb1_residue_dosage(samples, residues, position=71):
    """Dosage (0-2) of DQB1 alleles carrying one of `residues` at `position`. Ambiguous types ('03:01/04') count
    when every alternative carries the same residue; missing or unmappable types count as non-carriers (warning)."""
    rmap, _ = dqb1_residue_map(position)
    _, hla = read_panel_and_hla()
    hl = hla.reindex(samples)

    def carry(x):
        if not isinstance(x, str) or ":" not in x:
            return None
        f = x.strip().replace("*", "").split(":")
        rs = {rmap.get(f[0] + ":" + a) for a in f[1].split("/")}
        return None if None in rs or len(rs) != 1 else float(rs.pop() in residues)

    d = np.zeros(len(samples))
    bad = 0
    for c in ("HLA-DQB1 1", "HLA-DQB1 2"):
        v = hl[c].map(carry)
        bad += int(v.isna().sum())
        d += v.fillna(0.0).astype(float).values
    if bad:
        print(f"WARNING DQB1 position {position}: {bad} haplotypes with a missing or unmappable type (non-carriers)",
              flush=True)
    return d


def corr_rows(G, y):
    """Pearson r of each row of G (SNPs x samples) with y (samples)."""
    return corr_matrix(G, np.asarray(y, dtype=np.float64)[:, None])[:, 0]


def corr_matrix(G, M):
    """Pearson r of each row of G (SNPs x samples) with each column of M (samples x markers)."""
    Gc = G.astype(np.float64) - G.mean(1, keepdims=True)
    Mc = M - M.mean(0, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        return (Gc @ Mc) / np.outer(np.sqrt((Gc ** 2).sum(1)), np.sqrt((Mc ** 2).sum(0)))


def load_ld(name):
    z = np.load(LD / f"{name}.npz", allow_pickle=False)
    kg = pd.DataFrame({"pos37": z["pos37"], "pos38": z["pos38"], "ref": z["ref"].astype(str), "alt": z["alt"].astype(str),
                       "af": z["af"]})
    kg["row"] = np.arange(len(kg))
    kg["pal"] = [(a, b) in PALINDROMIC for a, b in zip(kg["ref"], kg["alt"])]
    return kg, z["R"], [str(x) for x in z["names"]]


# ------------------------------------------------------------------------------------------- summary statistics
def std_frame(df, chrom="chromosome", pos="base_pair_location", ea="effect_allele", oa="other_allele", beta="beta",
              se="standard_error", z=None, n=None, info=None, p=None, logp=None):
    o = pd.DataFrame({"chrom": df[chrom].astype(str), "pos": pd.to_numeric(df[pos], errors="coerce"),
                      "ea": df[ea].fillna("NA").astype(str).str.upper(),
                      "oa": df[oa].fillna("NA").astype(str).str.upper()})
    o["z"] = pd.to_numeric(df[z], errors="coerce") if z else (pd.to_numeric(df[beta], errors="coerce") /
                                                               pd.to_numeric(df[se], errors="coerce"))
    o["n"] = pd.to_numeric(df[n], errors="coerce") if n else np.nan
    o["info"] = pd.to_numeric(df[info], errors="coerce") if info else np.nan
    if p:
        o["p"] = pd.to_numeric(df[p], errors="coerce")
    elif logp:
        o["p"] = 10 ** (-pd.to_numeric(df[logp], errors="coerce"))
    else:
        o["p"] = 2 * stats.norm.sf(np.abs(o["z"]))
    return o.dropna(subset=["pos", "z"]).reset_index(drop=True)


def load_gc(label):
    """GWAS Catalog harmonised file, MHC and IL1A cis windows fetched by remote tabix (GRCh38)."""
    hdr = (DL / "gc" / f"{label}.header").read_text().rstrip("\n").split("\t")
    parts = []
    for reg in ("mhc", "cis"):
        fn = DL / "gc" / f"{label}.{reg}.tsv"
        if fn.stat().st_size == 0:
            raise ValueError(f"{label} {reg}: empty region file")
        parts.append(pd.read_csv(fn, sep="\t", header=None, names=hdr, dtype={"chromosome": str}, low_memory=False))
    df = pd.concat(parts, ignore_index=True)
    return std_frame(df, n="n" if "n" in hdr else None)


def load_dbds(trait, min_info=0.8):
    d = pd.read_csv(DL / "dbds" / f"{trait}_mhc.tsv.gz", sep="\t", dtype={"chromosome": str}, low_memory=False)
    o = std_frame(d, n="n", info="info", p="p")
    return o[o["info"] >= min_info].reset_index(drop=True)


def align(o, kg, build=None):
    """Match summary statistics to the 1000 Genomes SNPs by position (GRCh37 or GRCh38, whichever matches more) and
    alleles; z_alt is the z of the 1000 Genomes ALT allele. Palindromic SNPs are dropped, and so are rows with a
    sample size below 80% of the maximum."""
    o = o[(o["ea"].str.len() == 1) & ((o["oa"].str.len() <= 1) | o["oa"].isin(["NA", "NAN"]))]
    best = None
    for b in ([build] if build else ["37", "38"]):
        m = kg.merge(o[o["chrom"] == "6"], left_on=f"pos{b}", right_on="pos")
        nao = m["oa"].isin(["NA", "NAN", ""])
        same = (m["ea"] == m["alt"]) & ((m["oa"] == m["ref"]) | nao)
        flip = (m["ea"] == m["ref"]) & ((m["oa"] == m["alt"]) | nao)
        m = m[same | flip].copy()
        m["z_alt"] = np.where(m["ea"] == m["alt"], m["z"], -m["z"])
        m = m[~m["pal"]].drop_duplicates("row")
        if best is None or len(m) > len(best[1]):
            best = (b, m)
    b, m = best
    if m["n"].notna().any():
        m = m[(m["n"] >= 0.8 * m["n"].max()) | m["n"].isna()]
    m = m.copy()
    m["build"] = b
    return m.reset_index(drop=True)


def cis_min_p(o, build):
    lo, hi = CIS38 if build == "38" else CIS37
    c = o[(o["chrom"] == "2") & (o["pos"] >= lo) & (o["pos"] <= hi)]
    if len(c) == 0:
        raise ValueError("no rows in the IL1A cis window")
    return {"n_cis": int(len(c)), "cis_min_p": float(c["p"].min())}
