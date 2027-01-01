"""Which HLA-DRB1 alleles carry asparagine at position 77, the residue that marks the Olink associations of the
lysosome-pathway proteins, and how common it and DRB1*03:01 are in Europeans.

Inputs: IPD-IMGT/HLA 3.66.0 DRB1 protein alignment; 1000 Genomes HLA types (two-field) and sample panel.
Output: results/drb1_pos77.tsv   residue at position 77 for every two-field DRB1 group seen in 1000 Genomes European
                                 samples, with its allele frequency there
        results/drb1_pos77.json  European frequency of each position-77 residue, of N77 and of DRB1*03:01, and the
                                 groups carrying N77
Numbering is mature-protein numbering anchored at the alignment's '1' tick (leader positions -29 to -1, no position 0);
known residues (DRB1*01:01 C30, *04:01 K71 and H13, *03:01 R74) are checked.
"""
import collections
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

OWN = DATA / "dr3-lysosomal-proteins"
ALN = OWN / "imgt" / "DRB1_prot_3660.txt"
TYPES = OWN / "kg" / "20181129_HLA_types_full_1000_Genomes_Project_panel.txt"
PANEL = OWN / "kg" / "integrated_call_samples_v3.20130502.ALL.panel"
RES = HERE / "results"


def parse_alignment(path):
    lines = open(path).read().split("\n")
    seqs, order, ref, lead_len, first = {}, [], None, None, True
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.strip().startswith("Prot"):
            tick = lines[i + 1]
            j = i + 2
            while j < len(lines) and lines[j].strip() and not lines[j].strip().startswith("Prot"):
                m = re.match(r"^\s*(\S+\*\S+)\s+(.*)$", lines[j])
                if m:
                    name, s = m.group(1), m.group(2)
                    if first and ref is None:
                        ref = name
                        col0 = lines[j].index(s)
                        ticks = [k for k, c in enumerate(tick) if c == "|"]
                        labels = line.split()[1:]
                        if labels[-1] != "1":
                            raise RuntimeError(f"unexpected first block labels {labels}")
                        lead_len = len(lines[j][col0:ticks[-1]].replace(" ", ""))
                    if name not in seqs:
                        seqs[name] = ""
                        order.append(name)
                    seqs[name] += s.replace(" ", "")
                j += 1
            first = False
            i = j
        else:
            i += 1
    r = seqs[ref]
    col_of, n_res = {}, 0
    for k, c in enumerate(r):
        if c == ".":
            continue
        n_res += 1
        p = n_res - lead_len
        col_of[p if p >= 1 else p - 1] = k

    def residue(name, pos):
        s, k = seqs[name], col_of[pos]
        if k >= len(s):
            return "*"
        c = s[k]
        return r[k] if c == "-" else c
    return order, residue


order, residue = parse_alignment(ALN)
by_group = collections.defaultdict(list)
for a in order:
    by_group[":".join(a.split("*")[1].split(":")[:2])].append(a)


def group_residue(group, pos):
    """Most common known residue among the full alleles of a two-field group."""
    c = collections.Counter(residue(a, pos) for a in by_group[group])
    for k in ("*", ".", "X"):
        c.pop(k, None)
    return c.most_common(1)[0][0] if c else "?"


for g, p, want in [("01:01", 30, "C"), ("04:01", 71, "K"), ("03:01", 74, "R"), ("04:01", 13, "H")]:
    got = group_residue(g, p)
    if got != want:
        raise RuntimeError(f"numbering check failed: DRB1*{g} position {p} is {got}, expected {want}")

eur = {l.split("\t")[0] for l in open(PANEL).read().strip().split("\n")[1:] if l.split("\t")[2] == "EUR"}
alleles = []
with open(TYPES) as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    i1, i2, isid = hdr.index("HLA-DRB1 1"), hdr.index("HLA-DRB1 2"), hdr.index("Sample ID")
    for line in fh:
        t = line.rstrip("\n").split("\t")
        if t[isid] in eur:
            alleles += [t[i1].strip().lstrip("*"), t[i2].strip().lstrip("*")]
cnt = collections.Counter(alleles)
n = len(alleles)
RES.mkdir(exist_ok=True)
res77 = {g: (group_residue(g, 77) if g in by_group else "?") for g in cnt}
with open(RES / "drb1_pos77.tsv", "w") as fh:
    fh.write("drb1_group\tpos77\teur_count\teur_freq\n")
    for g in sorted(cnt):
        fh.write(f"{g}\t{res77[g]}\t{cnt[g]}\t{cnt[g] / n:.6f}\n")
by_res = collections.Counter()
for g, k in cnt.items():
    by_res[res77[g]] += k
n77 = sorted(g for g in cnt if res77[g] == "N")
out = {"n_eur_samples": n // 2, "n_alleles": n,
       "pos77_freq": {k: v / n for k, v in sorted(by_res.items())},
       "n77_groups": n77, "n77_count": sum(cnt[g] for g in n77), "n77_freq": sum(cnt[g] for g in n77) / n,
       "drb1_0301_count": cnt["03:01"], "drb1_0301_freq": cnt["03:01"] / n}
json.dump(out, open(RES / "drb1_pos77.json", "w"), indent=1, sort_keys=True)
print(json.dumps(out, indent=1))
