"""Digitize the adenoma panels of Fig. 6 (A, B, C, E, F) and Fig. S6M.

Axis calibration: the y axis is the column with the most neutral-dark pixels in the left third of the panel box, the x
axis the row with the most in the lower half; tick marks are short dark runs in a narrow band beside each axis. The
detected ticks must match the printed tick values one for one, and a straight-line fit maps pixels to data units.

Marks: red pixels (and, in the scatter panels, blue pixels) form connected components after a morphological opening
that removes thin lines (the ellipse drawn in Fig. 6A). The number of marks in a component is its area divided by the
single-mark area (median area of the compact components of that color and column), rounded; a component holding
several marks is split by k-means on its pixels. This automated count is reported as is.

digitize_corrections.tsv then records what a large language model (Claude Opus 5.5, Anthropic) decided from 4x-8x
zooms of the native image, where overlapping marks defeat the area rule: `k` sets the number of marks in the component that contains pixel (x, y); `add` adds a
mark hidden behind another one at (x, y). The corrected set is the digitization used downstream; overlays of every
mark are written to DATA/berberine-adenoma-marker/overlays/ for checking.

Writes results/axis_calibration.tsv, results/marks.tsv (one row per mark), results/counts.tsv.
"""
import csv

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage

from common import PANELS, RES, OVER, HERE, load_rgb

RES.mkdir(parents=True, exist_ok=True)
OVER.mkdir(parents=True, exist_ok=True)
IMGS = {k: load_rgb(k) for k in ("fig6", "figS6")}


def runs(idx, gap=2):
    if len(idx) == 0:
        return []
    out, cur = [], [idx[0]]
    for r in idx[1:]:
        if r - cur[-1] <= gap:
            cur.append(r)
        else:
            out.append(cur)
            cur = [r]
    out.append(cur)
    return out


def masks(im):
    R, G, B = im[..., 0], im[..., 1], im[..., 2]
    g = (R + G + B) / 3.0
    dark = (g < 120) & (np.abs(R - B) < 40) & (np.abs(R - G) < 40)
    red = (R > 120) & (R - np.maximum(G, B) > 60)
    blue = (B > 70) & (B - np.maximum(R, G) > 40)
    return dark, red, blue


def calibrate(name, cfg):
    x0, x1, y0, y1 = cfg["box"]
    dark, _, _ = masks(IMGS[cfg["img"]][y0:y1, x0:x1])
    H, W = dark.shape
    yax = int(np.argmax(dark[:, : W // 3].sum(0)))
    xax = int(H // 2 + np.argmax(dark[H // 2:, :].sum(1)))
    ycol = np.where(dark[:, yax])[0]
    top = int(ycol.min())
    band = dark[top - 2: xax + 3, max(yax - 12, 0): yax - 1]
    yt = [top - 2 + float(np.mean(r)) for r in runs(np.where(band.sum(1) >= 3)[0])]
    if len(yt) != len(cfg["yticks"]):
        raise SystemExit(f"{name}: {len(yt)} y ticks detected {yt}, expected {len(cfg['yticks'])}")
    ty = np.array(sorted(yt, reverse=True)) + y0          # bottom first
    sy, iy = np.polyfit(ty, cfg["yticks"], 1)
    ry = np.abs(np.array(cfg["yticks"]) - (sy * ty + iy)).max() / abs(sy)
    out = dict(panel=name, y_axis_col=x0 + yax, x_axis_row=y0 + xax, y_ticks_px=";".join(f"{t:.1f}" for t in ty),
               y_slope=sy, y_intercept=iy, y_resid_px=ry)
    if cfg["kind"] == "scatter":
        xrow = np.where(dark[xax, :])[0]
        right = int(xrow.max())
        bandx = dark[xax + 2: xax + 9, yax - 3: right + 3]
        xt = [yax - 3 + float(np.mean(r)) for r in runs(np.where(bandx.sum(0) >= 3)[0])]
        if len(xt) != len(cfg["xticks"]):
            raise SystemExit(f"{name}: {len(xt)} x ticks detected {xt}, expected {len(cfg['xticks'])}")
        tx = np.array(sorted(xt)) + x0
        sx, ix = np.polyfit(tx, cfg["xticks"], 1)
        rx = np.abs(np.array(cfg["xticks"]) - (sx * tx + ix)).max() / abs(sx)
        out.update(x_ticks_px=";".join(f"{t:.1f}" for t in tx), x_slope=sx, x_intercept=ix, x_resid_px=rx)
    if max(out["y_resid_px"], out.get("x_resid_px", 0)) > 1.0:
        raise SystemExit(f"{name}: tick fit residual above 1 px: {out}")
    return out


def components(mask, min_area):
    lab, n = ndimage.label(mask)
    comps = []
    for i, sl in enumerate(ndimage.find_objects(lab)):
        m = lab[sl] == i + 1
        a = int(m.sum())
        if a < min_area:
            continue
        ys, xs = np.nonzero(m)
        comps.append(dict(id=i + 1, area=a, ys=ys + sl[0].start, xs=xs + sl[1].start,
                          h=sl[0].stop - sl[0].start, w=sl[1].stop - sl[1].start))
    return lab, comps


def split(c, k, init=None):
    P = np.column_stack([c["ys"], c["xs"]]).astype(float)
    if k == 1:
        return [P.mean(0)]
    if init is None:
        ax = 0 if c["h"] >= c["w"] else 1
        cen = np.tile(P.mean(0), (k, 1))
        cen[:, ax] = np.quantile(P[:, ax], (np.arange(k) + 0.5) / k)
    else:
        cen = np.array(init, float)
    for _ in range(100):
        lb = ((P[:, None, :] - cen[None]) ** 2).sum(-1).argmin(1)
        new = np.array([P[lb == j].mean(0) if (lb == j).any() else cen[j] for j in range(k)])
        if np.allclose(new, cen):
            break
        cen = new
    return list(cen)


corr = list(csv.DictReader(open(HERE / "digitize_corrections.tsv"), delimiter="\t", ))
corr = [r for r in corr if not r["panel"].startswith("#")]

cal_rows, mark_rows, count_rows = [], [], []
for name, cfg in PANELS.items():
    cal = calibrate(name, cfg)
    cal_rows.append(cal)
    x0, x1, y0, y1 = cfg["box"]
    im = IMGS[cfg["img"]]
    dark, red, blue = masks(im)
    # marks live right of the y axis and above the x axis
    region = np.zeros(red.shape, bool)
    region[y0: cal["x_axis_row"] + (0 if cfg["kind"] == "scatter" else -1),
           cal["y_axis_col"] + (-8 if cfg["kind"] == "scatter" else 2): x1] = True
    if cfg["kind"] == "scatter":
        colours = {"Rec": red, "Non-rec": blue}
        # drop the legend (above the top y tick) and the text block of r and P
        top_tick = float(cal["y_ticks_px"].split(";")[-1])
        region[: int(top_tick) - 6, :] = False
    else:
        colours = {"marks": red}
    for col, m0 in colours.items():
        m = ndimage.binary_closing(m0 & region, structure=np.ones((3, 3)))
        m = ndimage.binary_opening(m, structure=np.ones((3, 3)), iterations=2 if cfg["img"] == "fig6" else 1)
        m &= region
        lab, comps = components(m, 8 if cfg["img"] == "figS6" else 20)
        if cfg["kind"] == "violin":
            cx = np.sort([c["xs"].mean() for c in comps])
            gap = int(np.argmax(np.diff(cx)))
            boundary = (cx[gap] + cx[gap + 1]) / 2
            for c in comps:
                c["group"] = "Rec" if c["xs"].mean() < boundary else "Non-rec"
        else:
            for c in comps:
                c["group"] = col
        for g in sorted({c["group"] for c in comps}):
            gc = [c for c in comps if c["group"] == g]
            wmed = np.median([min(c["h"], c["w"]) for c in gc])
            singles = [c["area"] for c in gc if max(c["h"], c["w"]) <= 1.3 * wmed]
            a1 = float(np.median(singles))
            n_auto = 0
            for c in gc:
                k_auto = max(1, int(round(c["area"] / a1)))
                n_auto += k_auto
                k, how, init = k_auto, "auto", None
                for r in corr:
                    if r["panel"] == name and r["action"] == "k" and lab[int(r["y"]), int(r["x"])] == c["id"]:
                        k, how = int(r["k"]), "corrected_k"
                        r["_used"] = True
                for cy, cx_ in split(c, k, init):
                    mark_rows.append(dict(panel=name, group=g, x_px=round(float(cx_), 2), y_px=round(float(cy), 2),
                                          comp_area=c["area"], single_area=round(a1, 1), k=k, source=how))
            for r in corr:
                if r["panel"] == name and r["action"] == "add" and r["group"] == g:
                    mark_rows.append(dict(panel=name, group=g, x_px=float(r["x"]), y_px=float(r["y"]),
                                          comp_area=-1, single_area=round(a1, 1), k=1, source="added"))
                    r["_used"] = True
            count_rows.append(dict(panel=name, group=g, auto_count=n_auto,
                                   final_count=sum(1 for x in mark_rows if x["panel"] == name and x["group"] == g),
                                   single_area=round(a1, 1), components=len(gc)))

unused = [r for r in corr if not r.get("_used")]
if unused:
    raise SystemExit(f"corrections that matched nothing: {unused}")

# data units
calmap = {c["panel"]: c for c in cal_rows}
for r in mark_rows:
    c = calmap[r["panel"]]
    r["y_value"] = round(c["y_slope"] * r["y_px"] + c["y_intercept"], 5)
    r["x_value"] = round(c["x_slope"] * r["x_px"] + c["x_intercept"], 5) if "x_slope" in c else ""

mark_rows.sort(key=lambda r: (r["panel"], r["group"], r["y_px"], r["x_px"]))
for path, rows in ((RES / "axis_calibration.tsv", cal_rows), (RES / "marks.tsv", mark_rows), (RES / "counts.tsv", count_rows)):
    keys = list(rows[0].keys())
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, keys, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})

for c in count_rows:
    print(f"{c['panel']:4s} {c['group']:8s} auto {c['auto_count']:3d}  final {c['final_count']:3d}  "
          f"(single-mark area {c['single_area']}, {c['components']} components)")

# overlays for checking by eye (not part of the published outputs)
for name, cfg in PANELS.items():
    x0, x1, y0, y1 = cfg["box"]
    z = 4 if cfg["img"] == "fig6" else 6
    crop = Image.fromarray(IMGS[cfg["img"]][y0:y1, x0:x1].astype(np.uint8)).resize(((x1 - x0) * z, (y1 - y0) * z), Image.LANCZOS)
    d = ImageDraw.Draw(crop)
    for r in mark_rows:
        if r["panel"] != name:
            continue
        X, Y = (r["x_px"] - x0 + 0.5) * z, (r["y_px"] - y0 + 0.5) * z
        colr = {"auto": (0, 160, 0), "corrected_k": (255, 140, 0), "added": (160, 0, 200)}[r["source"]]
        d.line([X - 6, Y, X + 6, Y], fill=colr, width=2)
        d.line([X, Y - 6, X, Y + 6], fill=colr, width=2)
    crop.save(OVER / f"overlay_{name}.png")
