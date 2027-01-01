"""Random access to a remote bgzipped MAF through its taffy index (.tai) and HTTP range requests.
.tai lines: '<seq>\t<pos>\t<voffset>' (absolute) or '*\t<dpos>\t<dvoffset>' (delta from the previous line, same seq)."""
import gzip, struct, time, zlib, urllib.request
import numpy as np

UA = "Mozilla/5.0 (compatible; generic-research-client/1.0)"


def load_tai(path):
    tmp, cur, pos, off = {}, None, 0, 0
    for line in open(path):
        a, b, c = line.rstrip("\n").split("\t")
        if a == "*":
            pos += int(b); off += int(c)
        else:
            cur, pos, off = a, int(b), int(c)
        tmp.setdefault(cur, []).append((pos, off))
    idx = {}
    for k, v in tmp.items():
        arr = np.array(v, dtype=np.int64)
        idx[k] = arr[np.argsort(arr[:, 0], kind="stable")]
    return idx


def _get(url, a, b, tries=7):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA, "Range": f"bytes={a}-{b}"})
            with urllib.request.urlopen(req, timeout=180) as r:
                data = r.read()
            if not data:
                raise IOError("empty range")
            return data
        except Exception as ex:  # network errors are retried, then raised
            print("retry range", a, b, ex, flush=True)
            time.sleep(5 * 2 ** k)
    raise RuntimeError(f"range fetch failed {url} {a}-{b}")


class BgzfStream:
    """Sequential reader of bgzf blocks from a compressed offset, fetched in 2 MB chunks."""
    def __init__(self, url, coff, chunk=2 << 20):
        self.url, self.pos, self.chunk, self.buf, self.bytes_fetched = url, coff, chunk, b"", 0

    def _fill(self, need):
        while len(self.buf) < need:
            data = _get(self.url, self.pos, self.pos + self.chunk - 1)
            self.bytes_fetched += len(data); self.pos += len(data); self.buf += data
            time.sleep(0.5)

    def next_block(self):
        self._fill(18)
        if self.buf[:4] != b"\x1f\x8b\x08\x04":
            raise ValueError("not a bgzf block header")
        xlen = struct.unpack("<H", self.buf[10:12])[0]
        self._fill(12 + xlen)
        extra, j, bsize = self.buf[12:12 + xlen], 0, None
        while j < xlen:
            si1, si2, slen = extra[j], extra[j + 1], struct.unpack("<H", extra[j + 2:j + 4])[0]
            if si1 == 66 and si2 == 67:
                bsize = struct.unpack("<H", extra[j + 4:j + 6])[0]
            j += 4 + slen
        total = bsize + 1
        self._fill(total)
        blk, self.buf = self.buf[:total], self.buf[total:]
        return zlib.decompress(blk[12 + xlen:total - 8], -15)


def fetch_blocks(url, tai, seq, start, end, max_bytes=60 << 20):
    """MAF blocks whose reference row (seq) overlaps [start, end) (0-based), each a list of s-line tuples
    (src, start, size, strand, srcSize, text), and the number of compressed bytes read."""
    arr = tai[seq]
    i = max(np.searchsorted(arr[:, 0], start, side="right") - 1, 0)
    voff = int(arr[i, 1])
    st = BgzfStream(url, voff >> 16)
    text = st.next_block()[voff & 0xFFFF:]
    blocks, cur, done, pending = [], None, False, ""
    while not done:
        lines = (pending + text.decode()).split("\n")
        pending = lines.pop()
        for ln in lines:
            if ln.startswith("a"):
                if cur:
                    r = cur[0]
                    if r[0] == seq and r[1] >= end:
                        done = True; cur = None; break
                    if r[0] == seq and r[1] + r[2] > start:
                        blocks.append(cur)
                cur = []
            elif (ln.startswith("s ") or ln.startswith("s\t")) and cur is not None:
                f = ln.split()
                cur.append((f[1], int(f[2]), int(f[3]), f[4], int(f[5]), f[6]))
        if done:
            break
        if st.bytes_fetched > max_bytes:
            raise RuntimeError(f"exceeded max bytes for {seq}:{start}-{end}")
        try:
            text = st.next_block()
        except ValueError:
            break
    if cur and not done:
        r = cur[0]
        if r[0] == seq and r[1] < end and r[1] + r[2] > start:
            blocks.append(cur)
    return blocks, st.bytes_fetched


def save_blocks(path, blocks):
    with gzip.open(path, "wt") as fh:
        for b in blocks:
            fh.write("a\n")
            for (src, st, size, strand, srcsize, text) in b:
                fh.write(f"s {src} {st} {size} {strand} {srcsize} {text}\n")


def load_blocks(path):
    blocks = []
    with gzip.open(path, "rt") as fh:
        for ln in fh:
            if ln.startswith("a"):
                blocks.append([])
            elif ln.startswith("s "):
                f = ln.split()
                blocks[-1].append((f[1], int(f[2]), int(f[3]), f[4], int(f[5]), f[6]))
    return blocks
