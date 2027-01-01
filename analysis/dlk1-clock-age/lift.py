"""GRCh38 -> GRCh37 position lift with the UCSC hg38ToHg19 chain (same-strand blocks only; None if unmapped)."""
import bisect
import gzip


def load_chain(path):
    blocks = {}  # target chrom -> sorted (tstart, tend, qchrom, qstart, qstrand)
    with gzip.open(path, "rt") as f:
        cur = None
        for line in f:
            p = line.split()
            if not p:
                continue
            if p[0] == "chain":
                cur = [p[2], int(p[5]), p[7], int(p[10]), p[9]]
                continue
            size = int(p[0])
            tname, tpos, qname, qpos, qstrand = cur
            blocks.setdefault(tname, []).append((tpos, tpos + size, qname, qpos, qstrand))
            if len(p) == 3:
                cur[1] = tpos + size + int(p[1])
                cur[3] = qpos + size + int(p[2])
    for k in blocks:
        blocks[k].sort()
    return blocks, {k: [b[0] for b in v] for k, v in blocks.items()}


class Lifter:
    def __init__(self, chain_path):
        self.blocks, self.starts = load_chain(chain_path)

    def __call__(self, chrom, pos1):
        """1-based GRCh38 position -> (chrom, 1-based GRCh37 position) or None."""
        c = "chr" + str(chrom)
        if c not in self.blocks:
            return None
        x = pos1 - 1
        i = bisect.bisect_right(self.starts[c], x) - 1
        if i < 0:
            return None
        t0, t1, q, q0, strand = self.blocks[c][i]
        if not (t0 <= x < t1) or strand != "+":
            return None
        return q.replace("chr", ""), q0 + (x - t0) + 1
