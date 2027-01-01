"""Extract the figure images embedded in the article PDFs and convert them to RGB.

Fig. 6 is page 11 of the main PDF (a 2050 x 1703 px CMYK JPEG, Adobe-inverted); Fig. S6 is page 13 of the Supporting
Information (a 1269 x 1366 px RGB JPEG). The JPEG streams are copied unchanged with poppler's pdfimages -j, their
SHA-256 is checked, and each is converted to an RGB PNG under DATA/berberine-adenoma-marker/img/.
"""
import hashlib
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from PIL import Image

from common import RAW, IMG

JOBS = [  # pdf, page, image index on the page, output name, expected sha256 of the JPEG stream
    ("PMC9811437.1.pdf", 11, 1, "fig6", "1aab7b5cc16a9292af5151192a63036c098e82017b009e807cb9f441ad849ae6"),
    ("ADVS-10-2202642-s001.pdf", 13, 0, "figS6", "8620457ffb05a806b17778bbade867ee2523bccbdd2a91b45e1b6c98edc8d0a1"),
]

IMG.mkdir(parents=True, exist_ok=True)
for pdf, page, idx, name, sha in JOBS:
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run(["pdfimages", "-j", "-f", str(page), "-l", str(page), str(RAW / pdf), f"{tmp}/x"], check=True)
        files = sorted(Path(tmp).iterdir())
        src = [f for f in files if f.name.startswith(f"x-{idx:03d}")]
        if len(src) != 1:
            raise SystemExit(f"{pdf} p{page}: expected one image {idx}, found {[f.name for f in files]}")
        got = hashlib.sha256(src[0].read_bytes()).hexdigest()
        if got != sha:
            raise SystemExit(f"{pdf} p{page}: JPEG sha256 {got} differs from the analyzed copy {sha}")
        shutil.copy(src[0], IMG / f"{name}.jpg")
    im = Image.open(IMG / f"{name}.jpg")
    if im.mode == "CMYK":
        # Adobe CMYK JPEGs store inverted ink values; invert, then convert ink to RGB.
        a = 255.0 - np.asarray(im).astype(float)
        c, m, y, k = (a[..., i] for i in range(4))
        rgb = np.stack([(255 - c) * (255 - k), (255 - m) * (255 - k), (255 - y) * (255 - k)], -1) / 255.0
        out = Image.fromarray(np.clip(np.round(rgb), 0, 255).astype(np.uint8))
    else:
        out = im.convert("RGB")
    out.save(IMG / f"{name}_rgb.png")
    print(f"{name}: {im.mode} {im.size} -> {IMG / (name + '_rgb.png')}")
