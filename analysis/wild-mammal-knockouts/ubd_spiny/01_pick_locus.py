"""Pick the Ubd locus from the dc-megablast hits of the mouse Ubd region against one genome.

HSPs on the same sequence within 20 kb of each other form a cluster; the cluster with the highest summed bit score is
the locus. Prints "<sequence>:<start>-<end>" padded by the given number of bases (samtools region syntax).

Usage: 01_pick_locus.py <blastn_region.tsv> <pad>
"""
import sys

COLS = "q s pid len qs qe ss se ev bit stitle".split()


def main():
    fn, pad = sys.argv[1], int(sys.argv[2])
    hits = []
    for line in open(fn):
        p = line.rstrip("\n").split("\t")
        r = dict(zip(COLS, p))
        seq = r["stitle"].split()[0]
        a, b = sorted((int(r["ss"]), int(r["se"])))
        hits.append((seq, a, b, float(r["bit"])))
    if not hits:
        raise SystemExit(f"no blastn hits in {fn}")
    hits.sort()
    clusters = []
    for seq, a, b, bit in hits:
        c = clusters[-1] if clusters else None
        if c and c["seq"] == seq and a - c["end"] < 20000:
            c["end"] = max(c["end"], b)
            c["bit"] += bit
        else:
            clusters.append(dict(seq=seq, start=a, end=b, bit=bit))
    best = max(clusters, key=lambda c: (c["bit"], -c["start"]))
    print(f"{best['seq']}:{max(1, best['start'] - pad)}-{best['end'] + pad}")


if __name__ == "__main__":
    main()
