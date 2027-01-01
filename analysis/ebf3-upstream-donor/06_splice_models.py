"""Model predictions (not measurements): SpliceAI and Pangolin scores at the EBF3 exon 8 donors for the six c.781+1/+2
substitutions, with control variants.

SpliceAI 1.3.1 (the five published Keras networks, averaged) and Pangolin (the published splice-probability models,
P(splice), for heart, liver, brain, and testis, three replicates each, averaged per tissue; these are model indices
0, 2, 4, and 6 and output channels 1, 4, 7, and 10, the models Pangolin's own variant scoring uses, not its usage
models) score the reference and the variant sequence
with 5,000 nt of flank on each side of a +/-500 nt output window; minus-strand genes are scored on the reverse
complement. Scores are read at the named splice-site bases, so the upstream donor's change is reported even when it
is small. Controls: two Frasier syndrome WT1 intron 9 variants (+4C>T and +5G>A at the +KTS donor), which in patients
lower the +KTS form and keep the -KTS form, and +1G>A at the constitutive EBF3 exon 7 donor.

usage: 06_splice_models.py HG38_FASTA OUT_TSV   (run by 06_splice_models.sh inside its own virtual environment)
"""
import glob
import os
import sys

import numpy as np
from pyfaidx import Fasta

FA, OUT = sys.argv[1], sys.argv[2]
D = 500
fa = Fasta(FA, as_raw=True, sequence_always_upper=True)

EBF3_SITES = {"MANE donor (c.781)": 129873452, "upstream donor (c.754)": 129873479, "exon 8 acceptor": 129873596}
WT1_SITES = {"+KTS donor": 32391972, "-KTS donor": 32391981}
E7_SITES = {"exon 7 donor": 129877768}
VARIANTS = [
    ("EBF3 c.781+1G>A", "chr10", 129873451, "C", "T", "-", EBF3_SITES),
    ("EBF3 c.781+1G>T", "chr10", 129873451, "C", "A", "-", EBF3_SITES),
    ("EBF3 c.781+1G>C", "chr10", 129873451, "C", "G", "-", EBF3_SITES),
    ("EBF3 c.781+2T>A", "chr10", 129873450, "A", "T", "-", EBF3_SITES),
    ("EBF3 c.781+2T>C", "chr10", 129873450, "A", "G", "-", EBF3_SITES),
    ("EBF3 c.781+2T>G", "chr10", 129873450, "A", "C", "-", EBF3_SITES),
    ("WT1 intron 9 +4C>T (Frasier)", "chr11", 32391968, "G", "A", "-", WT1_SITES),
    ("WT1 intron 9 +5G>A (Frasier)", "chr11", 32391967, "C", "T", "-", WT1_SITES),
    ("EBF3 exon 7 donor +1G>A", "chr10", 129877767, "C", "T", "-", E7_SITES),
]


def rc(s):
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def seqs(chrom, pos, ref, alt):
    s = fa[chrom][pos - 1 - 5000 - D: pos + 5000 + D]
    if s[5000 + D] != ref:
        raise SystemExit(f"reference mismatch at {chrom}:{pos}: {s[5000 + D]} vs {ref}")
    return s, s[:5000 + D] + alt + s[5000 + D + 1:]


def onehot(s):
    m = {"A": 0, "C": 1, "G": 2, "T": 3}
    x = np.zeros((len(s), 4), dtype=np.float32)
    for i, c in enumerate(s):
        if c in m:
            x[i, m[c]] = 1
    return x


# ---------- SpliceAI ----------
from keras.models import load_model  # noqa: E402
import spliceai  # noqa: E402

sa_models = [load_model(p, compile=False)
             for p in sorted(glob.glob(os.path.join(os.path.dirname(spliceai.__file__), "models", "spliceai*.h5")))]
if len(sa_models) != 5:
    raise SystemExit(f"expected 5 SpliceAI networks, found {len(sa_models)}")


def spliceai_pred(s, strand):
    x = s if strand == "+" else rc(s)
    p = np.mean([m.predict(onehot(x)[None], verbose=0)[0] for m in sa_models], axis=0)  # neither, acceptor, donor
    if strand == "-":
        p = p[::-1]
    return p[:, 1], p[:, 2]


# ---------- Pangolin ----------
import torch  # noqa: E402
import pangolin as _pg  # noqa: E402
from pangolin.model import Pangolin, L, W, AR  # noqa: E402

torch.manual_seed(0)
PG = os.path.join(os.path.dirname(_pg.__file__), "models")
pg_models = []
for i in (0, 2, 4, 6):
    for j in (1, 2, 3):
        m = Pangolin(L, W, AR)
        m.load_state_dict(torch.load(os.path.join(PG, f"final.{j}.{i}.3.v2"), map_location="cpu"))
        m.eval()
        pg_models.append(m)
TISSUE = ["heart", "liver", "brain", "testis"]
IN_MAP = np.asarray([[0, 0, 0, 0], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])


def pangolin_pred(s, strand):
    a = np.asarray([{"A": 1, "C": 2, "G": 3, "T": 4}.get(c, 0) for c in s])
    if strand == "-":
        a = (5 - a[::-1]) % 5
    x = torch.from_numpy(np.expand_dims(IN_MAP[a.astype("int8")].T, 0)).float()
    out = []
    for j in range(4):
        reps = []
        for m in pg_models[3 * j:3 * j + 3]:
            with torch.no_grad():
                y = m(x)[0][[1, 4, 7, 10][j], :].numpy()
            reps.append(y[::-1] if strand == "-" else y)
        out.append(np.mean(reps, axis=0))
    return np.array(out)  # (4 tissues, 2D+1) P(splice)


rows = []
for name, chrom, pos, ref, alt, strand, sites in VARIANTS:
    r, a = seqs(chrom, pos, ref, alt)
    sr_acc, sr_don = spliceai_pred(r, strand)
    sl_acc, sl_don = spliceai_pred(a, strand)
    pr, pl = pangolin_pred(r, strand), pangolin_pred(a, strand)
    base = pos - D
    for lab, gp in sites.items():
        k = gp - base
        acc = "acceptor" in lab
        s0 = float((sr_acc if acc else sr_don)[k])
        s1 = float((sl_acc if acc else sl_don)[k])
        rows.append([name, lab, gp, round(s0, 4), round(s1, 4), round(s1 - s0, 4),
                     round(float(pr[2, k]), 4), round(float(pl[2, k]), 4), round(float(pl[2, k] - pr[2, k]), 4),
                     round(float(np.max(pl[:, k] - pr[:, k])), 4), round(float(np.min(pl[:, k] - pr[:, k])), 4)])
    # largest SpliceAI change elsewhere in the window (any position other than the named sites)
    dd = np.maximum(np.abs(sl_acc - sr_acc), np.abs(sl_don - sr_don))
    named = {gp - base for gp in sites.values()}
    other = max((float(dd[k]), k) for k in range(2 * D + 1) if k not in named)
    rows.append([name, "largest change at any other position", base + other[1], "", "", round(other[0], 4),
                 "", "", "", "", ""])
    print("scored", name, flush=True)

with open(OUT, "w") as o:
    o.write("variant\tsite\tgenomic\tspliceai_ref\tspliceai_alt\tspliceai_delta\tpangolin_brain_ref\t"
            "pangolin_brain_alt\tpangolin_brain_delta\tpangolin_max_delta\tpangolin_min_delta\n")
    for r in rows:
        o.write("\t".join(map(str, r)) + "\n")
print("wrote", OUT)
