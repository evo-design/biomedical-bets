"""Step 07. Which primate alignment rows produce the negative 2023 scores? For a random sample (seed 34) of 30 duplicated
and 30 single-copy regime exons, 30 matched exons, and 15 fast-exon controls, read the 447-way alignment blocks around
each exon (exon +/- 3 kb) from two exports of the same alignment: the 2023 single-copy export (presumed input of the
UCSC 2023 primate track) and the corrected 2025 single-copy export. Blocks are read by HTTP range requests through the
taffy indexes and cached under DATA/.../maf_cache/, so a second run reads no network data.

Per exon (codon positions 1 and 2 only):
  negative site: 2023 primate phyloP <= -1; a site is explained by the 2023 rows if >= 2 primate rows differ from human
  a primate row is syntenic if its contig is the modal contig of that species' rows in the flanking blocks and it lies
  within 100 kb of their median position; a row is changed in 2025 if that species' 2025 row at the site is missing,
  gapped, on another contig, or more than 1 kb away
  classes (first match): N no negative site; E < 50% of negative sites explained by the 2023 rows; A2 >= 50% of the
  mismatching 2023 rows at negative sites are changed in 2025 (version-specific copy choice); A1 >= 50% of them are
  non-syntenic in 2023 and unchanged in 2025, so away from the gene in both exports (persistent paralogous rows);
  D otherwise (divergence at the orthologous locus)
Second part, for the A2 regime exons: are the replaced 2023 rows real extra copies in those genomes? Read the corrected
2025 export that keeps duplications and ask whether each replaced row appears there as an extra row of the same
species at the same locus (same contig, within 1 kb, with at least one other row of that species at the site); and
compare identity to human, over the exon's codon positions 1 and 2, of the 2023 and 2025 rows of the genomes whose rows
were replaced (genomes with at least 10 aligned bases in both exports).
Writes results/alignment_classes.tsv, results/alignment_sites.tsv.gz and results/alignment_copies.tsv."""
import re, sys
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd, pyBigWig
from common import OWN, RES, REF, TRACKS, SEED
import maf_access as mf

CGL = "https://cgl.gi.ucsc.edu/data/cactus/"
URL = {"v2023": CGL + "447-mammalian-2022v1-single-copy.maf.gz",
       "v2025": CGL + "447-mammalian-2022v1.fix2.single.maf.gz",
       "dup2025": CGL + "447-mammalian-2022v1.fix2.maf.gz"}
TAI = {k: mf.load_tai(OWN / "maf_index" / (u.split("/")[-1] + ".tai")) for k, u in URL.items()}
CACHE = OWN / "maf_cache"
FLANK = 3000
WORKERS = int(sys.argv[1]) if len(sys.argv) > 1 else 3
# species names in the alignment that differ from the model tree
RENAME = {"Ateles_geoffroyi": "Ateles_geoffroyi_a", "Hylobates_pileatus": "Hylobates_pileatus_a",
          "Nomascus_siki": "Nomascus_siki_a", "Pygathrix_nigripes": "Pygathrix_nigripes_a",
          "Atele_fusciceps": "Ateles_geoffroyi_b", "Cercopithecus_mitis": "Cercopithecus_albogularis",
          "Hoolock_hoolock": "Hoolock_leuconedys", "Hylobates_lar": "Hylobates_pileatus_b",
          "Mico_spnv": "Mico_schneideri", "Nomascus_leucogenys": "Nomascus_siki_b", "Pygathrix_nemaeus": "Pygathrix_nigripes_b"}
tree = [l for l in open(REF / "447-mammalian-2022v1.fix2.single.phyloP.rPrimatesAnc000.mod") if l.startswith("TREE:")][0]
PRIM = set(re.findall(r"([A-Za-z][A-Za-z0-9_]*):", tree)) - set(re.findall(r"\)([A-Za-z0-9_]+):", tree))
PRIM = {p for p in PRIM if not p.startswith("PrimatesAnc")} - {"Homo_sapiens", "hg38"}
print("07_alignment_rows: non-human primate genomes in the model tree", len(PRIM), flush=True)
P12 = np.load(OWN / "pos12.npz")

sc = pd.read_csv(OWN / "sets.tsv.gz", sep="\t").merge(pd.read_csv(OWN / "dupflags.tsv", sep="\t"), on="exon_id", how="left")
parts = []
for name, m, n in [("regime_dup", sc.regime & (sc.dup == True), 30), ("regime_single", sc.regime & (sc.single == True), 30),
                   ("matched", sc.matched, 30), ("fast_controls", sc.pc_dd, 15)]:
    s = sc[m].sample(n=min(n, int(m.sum())), random_state=SEED).copy()
    s["group"] = name
    parts.append(s)
S = pd.concat(parts)[["exon_id", "chrom", "start", "end", "group", "gene_name"]].reset_index(drop=True)


def cached(version, exon_id, chrom, a, b, max_bytes=60 << 20):
    d = CACHE / version; d.mkdir(parents=True, exist_ok=True)
    f = d / (exon_id.replace(":", "_") + f"_{a}_{b}.maf.gz")
    if f.exists():
        return mf.load_blocks(f)
    blocks, nb = mf.fetch_blocks(URL[version], TAI[version], f"hg38.{chrom}", a, b, max_bytes=max_bytes)
    if not blocks:
        raise RuntimeError(f"no alignment blocks for {exon_id} in {version}")
    tmp = f.with_suffix(".tmp"); mf.save_blocks(tmp, blocks); tmp.rename(f)
    print(f"   fetched {version} {exon_id}: {len(blocks)} blocks, {nb} bytes", flush=True)
    return blocks


def species_of(src):
    sp, _, ctg = src.partition(".")
    if sp not in PRIM and sp in RENAME:
        sp = RENAME[sp]
    return sp, ctg


def parse(blocks, chrom):
    """pos -> {species: (base, contig, forward position)}, reference bases, positions in blocks whose size fields
    disagree with their sequence, and per-species (contig, position, reference position) samples for the flank locus."""
    site, refb, bug, loci = {}, {}, set(), defaultdict(list)
    for b in blocks:
        ref = b[0]
        if not ref[0].endswith(chrom):
            continue
        blk_bug = any(len(t) - t.count("-") != size for (_, _, size, _, _, t) in b)
        rows = []
        for (src, st, size, strand, srcsize, text) in b[1:]:
            sp, ctg = species_of(src)
            if sp not in PRIM:
                continue
            arr = np.frombuffer(text.encode(), dtype=np.uint8)
            rows.append((sp, ctg, st, strand, srcsize, text, np.cumsum(arr != 45) - (arr != 45)))
        rpos = ref[1]
        for j, ch in enumerate(ref[5]):
            if ch == "-":
                continue
            d = {}
            for (sp, ctg, st, strand, srcsize, text, nb) in rows:
                p = st + int(nb[j])
                fp = p if strand == "+" else srcsize - 1 - p
                d[sp] = (text[j].upper(), ctg, fp)
                if j % 50 == 0:
                    loci[sp].append((ctg, fp, rpos))
            site[rpos] = d; refb[rpos] = ch.upper()
            if blk_bug:
                bug.add(rpos)
            rpos += 1
    return site, refb, bug, loci


def flank_locus(loci, s0, e0):
    out = {}
    for sp, L in loci.items():
        fl = [(c, p) for (c, p, rp) in L if rp < s0 or rp >= e0]
        if fl:
            mc = Counter(c for c, p in fl).most_common(1)[0][0]
            out[sp] = (mc, float(np.median([p for c, p in fl if c == mc])))
    return out


def fetch_exon(r):
    s0, e0 = int(r.start) - 1, int(r.end)
    return {k: cached(k, r.exon_id, r.chrom, max(0, s0 - FLANK), e0 + FLANK) for k in ["v2023", "v2025"]}


with ThreadPoolExecutor(WORKERS) as pool:
    BLK = dict(zip(S.exon_id, pool.map(fetch_exon, S.itertuples(index=False))))

bwp = pyBigWig.open(str(TRACKS["prim2023"]))
site_rows, summ = [], []
for r in S.itertuples(index=False):
    s0, e0 = int(r.start) - 1, int(r.end)
    V = {k: parse(BLK[r.exon_id][k], r.chrom) for k in ["v2023", "v2025"]}
    sc23 = np.array(bwp.values(r.chrom, s0, e0), dtype=float)
    FL = flank_locus(V["v2023"][3], s0, e0)
    neg = expl = nmis = nchanged = nnonsyn = nnonsyn_kept = nbug = 0
    nal23, nal25 = [], []
    for p in P12[r.exon_id]:
        p = int(p)
        sp23, sp25 = V["v2023"][0].get(p, {}), V["v2025"][0].get(p, {})
        hb = V["v2023"][1].get(p) or V["v2025"][1].get(p)
        if hb is None:
            continue
        a23 = {s: x for s, x in sp23.items() if x[0] not in "-N"}
        a25 = {s: x for s, x in sp25.items() if x[0] not in "-N"}
        m23 = {s: x for s, x in a23.items() if x[0] != hb}
        m25 = {s: x for s, x in a25.items() if x[0] != hb}
        v = sc23[p - s0]
        site_rows.append(dict(exon_id=r.exon_id, group=r.group, pos=p + 1, prim2023=v, aligned23=len(a23),
                              mismatch23=len(m23), aligned25=len(a25), mismatch25=len(m25), sizebug23=p in V["v2023"][2]))
        if np.isfinite(v) and v <= -1:
            neg += 1
            nal23.append(len(a23)); nal25.append(len(a25))
            nbug += p in V["v2023"][2]
            if len(m23) >= 2:
                expl += 1
                for s, (c, ctg, fp) in m23.items():
                    nmis += 1
                    fl = FL.get(s)
                    ns = not (fl is not None and fl[0] == ctg and abs(fl[1] - fp) <= 100_000)
                    x = sp25.get(s)
                    ch = x is None or x[0] in "-N" or x[1] != ctg or abs(x[2] - fp) > 1000
                    nnonsyn += ns
                    nchanged += ch
                    nnonsyn_kept += ns and not ch       # away from the gene in 2023 and at the same locus in 2025
    if neg == 0:
        cls = "N"
    elif expl / neg < 0.5:
        cls = "E"
    elif nchanged / max(1, nmis) >= 0.5:
        cls = "A2"
    elif nnonsyn_kept / max(1, nmis) >= 0.5:
        cls = "A1"
    else:
        cls = "D"
    summ.append(dict(exon_id=r.exon_id, group=r.group, gene_name=r.gene_name, n_pos12=len(P12[r.exon_id]), n_neg=neg,
                     frac_neg_explained23=expl / neg if neg else np.nan, n_mismatch_rows23=nmis,
                     frac_changed=nchanged / nmis if nmis else np.nan, frac_nonsyntenic23=nnonsyn / nmis if nmis else np.nan,
                     frac_nonsyntenic_kept=nnonsyn_kept / nmis if nmis else np.nan,
                     median_aligned23=np.median(nal23) if neg else np.nan, median_aligned25=np.median(nal25) if neg else np.nan,
                     frac_neg_sizebug23=nbug / neg if neg else np.nan,
                     missing_rows=bool(neg > 0 and np.median(nal23) < 0.7 * np.median(nal25)), cls=cls))
C = pd.DataFrame(summ)
C.to_csv(RES / "alignment_classes.tsv", sep="\t", index=False, float_format="%.4f")
X = pd.DataFrame(site_rows)
X.to_csv(RES / "alignment_sites.tsv.gz", sep="\t", index=False, float_format="%.4f",
         compression={"method": "gzip", "mtime": 0})  # no timestamp in the gzip header
print(pd.crosstab(C.group, C.cls, margins=True).to_string())
neg = X[X.prim2023 <= -1]
print(neg.groupby("group")[["mismatch23", "mismatch25"]].median().to_string())


# ---- second part: are the replaced 2023 rows real extra copies? (A2 regime exons) ----
def rows_at(blocks, chrom):
    out, ref = defaultdict(lambda: defaultdict(list)), {}
    for b in blocks:
        r0 = b[0]
        if not r0[0].endswith(chrom):
            continue
        rows = []
        for (s, st, size, strand, ss, text) in b[1:]:
            sp, ctg = species_of(s)
            if sp in PRIM:
                arr = np.frombuffer(text.encode(), dtype=np.uint8)
                rows.append((sp, ctg, st, strand, ss, text, np.cumsum(arr != 45) - (arr != 45)))
        p = r0[1]
        for j, ch in enumerate(r0[5]):
            if ch == "-":
                continue
            for (sp, ctg, st, strand, ss, text, nb) in rows:
                q = st + int(nb[j]); fp = q if strand == "+" else ss - 1 - q
                out[p][sp].append((text[j].upper(), ctg, fp))
            ref[p] = ch.upper(); p += 1
    return out, ref


A2 = C[(C.cls == "A2") & C.group.str.startswith("regime")]


def fetch_dup(r):
    chrom, rest, _ = r.exon_id.split(":"); s, e = map(int, rest.split("-"))
    return cached("dup2025", r.exon_id, chrom, s - 1, e, max_bytes=120 << 20)


with ThreadPoolExecutor(WORKERS) as pool:
    DUP = dict(zip(A2.exon_id, pool.map(fetch_dup, A2.itertuples(index=False))))
res = []
for r in A2.itertuples(index=False):
    chrom, rest, _ = r.exon_id.split(":"); s, e = map(int, rest.split("-")); s0, e0 = s - 1, e
    V = {"v2023": rows_at(BLK[r.exon_id]["v2023"], chrom), "v2025": rows_at(BLK[r.exon_id]["v2025"], chrom),
         "dup2025": rows_at(DUP[r.exon_id], chrom)}
    sc23 = np.array(bwp.values(chrom, s0, e0), dtype=float)
    n_changed = n_found = 0
    id23, id25 = defaultdict(list), defaultdict(list)
    replaced_sp = set()
    for p in P12[r.exon_id]:
        p = int(p)
        hb = V["v2023"][1].get(p) or V["v2025"][1].get(p)
        if hb is None:
            continue
        r23, r25, rd = V["v2023"][0].get(p, {}), V["v2025"][0].get(p, {}), V["dup2025"][0].get(p, {})
        neg = np.isfinite(sc23[p - s0]) and sc23[p - s0] <= -1
        if not neg:
            # identity is measured away from the negative sites, where the replaced genomes are chosen for
            # differing from human, so that the selection does not lower the 2023 identity by construction
            for sp, L in r23.items():
                if L[0][0] not in "-N":
                    id23[sp].append(L[0][0] == hb)
                x = r25.get(sp)
                if x and x[0][0] not in "-N":
                    id25[sp].append(x[0][0] == hb)
            continue
        for sp, L in r23.items():
            c, ctg, fp = L[0]
            if c in "-N" or c == hb:
                continue
            x = r25.get(sp)
            if not (x is None or x[0][0] in "-N" or x[0][1] != ctg or abs(x[0][2] - fp) > 1000):
                continue
            n_changed += 1
            replaced_sp.add(sp)
            dr = rd.get(sp, [])
            # an extra copy: the replaced locus is present and the genome has at least one other row at this site
            n_found += len(dr) >= 2 and any(d[1] == ctg and abs(d[2] - fp) <= 1000 for d in dr)
    # identity over the exon (outside its negative sites) for the genomes whose rows were replaced, same genomes in both exports
    both = sorted(sp for sp in replaced_sp if len(id23[sp]) >= 10 and len(id25[sp]) >= 10)
    res.append(dict(exon_id=r.exon_id, group=r.group, gene_name=r.gene_name, n_changed_rows=n_changed,
                    frac_changed_found_as_copy=n_found / n_changed if n_changed else np.nan,
                    n_replaced_genomes=len(replaced_sp), n_identity_genomes=len(both),
                    identity23=np.mean([np.mean(id23[sp]) for sp in both]) if both else np.nan,
                    identity25=np.mean([np.mean(id25[sp]) for sp in both]) if both else np.nan))
R = pd.DataFrame(res)
R.to_csv(RES / "alignment_copies.tsv", sep="\t", index=False, float_format="%.4f")
print(R.groupby("group")[["frac_changed_found_as_copy", "identity23", "identity25"]].median().round(3).to_string())
print("07_alignment_rows: A2 exons with >= 50% of replaced rows present as extra copies:",
      int((R.frac_changed_found_as_copy >= 0.5).sum()), "of", int(R.frac_changed_found_as_copy.notna().sum()))
