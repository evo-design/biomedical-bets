"""Figs. 2 to 15: each part's own figure, copied unchanged from <part>/figures/fig1.{pdf,png}.

Each part draws its figure with its own figure script (run by run_all.sh before this one). This script copies them, in
page order (the order of PARTS in 02_numbers.py), to figures/fig2 to figures/fig15 and copies the PNGs to
site/assets/figures/wild-mammal-knockouts/.
"""
import json
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
SITE = REPO / "site" / "assets" / "figures" / "wild-mammal-knockouts"
SITE.mkdir(parents=True, exist_ok=True)
(HERE / "figures").mkdir(exist_ok=True)

figs = json.load(open(HERE / "numbers.json"))["figures"]      # written by 02_numbers.py
for part, name in figs.items():
    if part == "overview":
        continue
    stem = name.removesuffix(".png")
    for ext in (".pdf", ".png"):
        src = HERE / part / "figures" / f"fig1{ext}"
        if not src.exists():
            raise FileNotFoundError(f"{src} is missing; run the part's figure script first")
        shutil.copyfile(src, HERE / "figures" / f"{stem}{ext}")
    shutil.copyfile(HERE / "figures" / f"{stem}.png", SITE / f"{stem}.png")
    print(f"{part}: figures/{stem}.png")
