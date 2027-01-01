"""List the members of every MRF zip archive in the two Allen alignment directories ("MRF", labelled Gencode v3c, and
"MRF_BigWig_Gencode_v10/mrf") by reading each archive's central directory with HTTP range requests (the last 256 kB
of the file, written at the right offset into a sparse temporary file), without downloading the archives.
Writes DATA/allen/zip_members.tsv (directory, archive, member, size, CRC-32, date). Called by fetch_data.sh."""
import os
import re
import tempfile
import time
import urllib.request
import zipfile

from common import D

UA = {"User-Agent": "Mozilla/5.0 (compatible; research-client/1.0)"}
DIRS = {"v3c": ("https://download.alleninstitute.org/brainspan/MRF/", D / "allen" / "listing_v3c_mrf.html"),
        "v10": ("https://download.alleninstitute.org/brainspan/MRF_BigWig_Gencode_v10/mrf/", D / "allen" / "listing_v10_mrf.html")}
rows = []
with tempfile.TemporaryDirectory() as tmp:
    for tag, (base, listing) in DIRS.items():
        names = sorted(set(re.findall(r'href="\./([^"]+\.zip)"', open(listing).read())))
        assert names, f"no zip archives listed in {listing}"
        for n in names:
            url = base + n
            req = urllib.request.Request(url, method="HEAD", headers=UA)
            size = int(urllib.request.urlopen(req, timeout=60).headers["Content-Length"])
            tail = min(size, 262144)
            req = urllib.request.Request(url, headers={**UA, "Range": f"bytes={size - tail}-{size - 1}"})
            data = urllib.request.urlopen(req, timeout=120).read()
            assert len(data) == tail, (url, len(data), tail)
            fn = os.path.join(tmp, f"{tag}_{n}")
            with open(fn, "wb") as f:
                f.truncate(size)
                f.seek(size - tail)
                f.write(data)
            with zipfile.ZipFile(fn) as z:
                for i in z.infolist():
                    rows.append((tag, n, i.filename, i.file_size, f"{i.CRC:08x}", "%04d-%02d-%02d" % i.date_time[:3]))
            os.remove(fn)
            time.sleep(0.3)
out = D / "allen" / "zip_members.tsv"
with open(str(out) + ".part", "w") as f:
    f.write("dir\tarchive\tmember\tsize\tcrc32\tdate\n")
    for r in sorted(rows):
        f.write("\t".join(map(str, r)) + "\n")
os.replace(str(out) + ".part", out)
print(f"{len(rows)} members from {len(set((r[0], r[1]) for r in rows))} archives -> {out}")
