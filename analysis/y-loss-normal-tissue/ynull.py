"""Shared estimator for the fraction of Y-null cells in single-cell RNA data (imported by the numbered scripts).

A cell is Y-silent when it has zero UMIs from all seven Y-linked genes of the X-Y homolog pairs. Some Y-retaining
cells show zero Y UMIs by chance (dropout), because these genes are captured at low counts. The dropout rate is
estimated from the same cells' X-linked homologs, sampled down to the Y level:

  within a stratum (a donor, or a donor and cell state), lambda_Y = Y UMIs / total UMIs, lambda_X likewise, and
  r = lambda_Y / lambda_X; cells with lambda_Y * total UMIs >= 5 are informative;
  z_Y    = share of informative cells with zero Y UMIs;
  z_null = share expected with zero UMIs if their X-homolog counts x_i were thinned to the Y level, either by one
           binomial draw per cell (the original scheme, seeded) or exactly, as the mean of (1 - r) ** x_i;
  f      = (z_Y - z_null) / (1 - z_null), floored at 0, pooled over strata; 95% CI from 1,000 bootstrap resamples
           of cells.

Thinning is exact when the Y and X UMIs of every cell in a stratum are Poisson counts at the same Y/X ratio r. Observed
Y counts vary more between cells than that (the ratio itself varies), so a stricter, wider null (column p0i) is also
reported: the negative binomial prediction for a Poisson Y count at r times an X level with a flat prior given x,
  P(no Y UMI | x) = (1 + r) ** -(x + 1).
"""
import numpy as np
import pandas as pd

Y_GENES = ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "USP9Y", "EIF1AY", "ZFY"]
X_GENES = ["RPS4X", "DDX3X", "KDM5C", "KDM6A", "USP9X", "EIF1AX", "ZFX"]
ACT_GENES = ["CEACAM5", "MSLN"]
MIN_EXPECTED_Y = 5
N_BOOT = 1000


def load(path):
    df = pd.read_csv(path, sep="\t", low_memory=False)
    df["y"] = df[Y_GENES].sum(axis=1)
    df["x"] = df[X_GENES].sum(axis=1)
    df["act"] = (df[ACT_GENES].sum(axis=1) >= 1)
    df.index = df.index.astype(object)
    return df


def zero_table(df, keys, min_cells=1, rng=None, lam_y=None, min_exp=MIN_EXPECTED_Y):
    """Informative cells of every stratum with their zero-Y indicator and dropout probability.

    keys: columns defining strata. min_cells: smallest stratum used. rng: if given, also one binomial thinning draw
    per cell (column zt). lam_y: optional function(stratum key) -> lambda_Y to use instead of the stratum's own
    (used to score female cells against male Y levels). min_exp: informative-cell threshold on lambda_Y x depth.
    """
    parts = []
    for k, g in df.groupby(keys, sort=True):
        if len(g) < min_cells:
            continue
        lam_x = g.x.sum() / g.N.sum()
        ly = (g.y.sum() / g.N.sum()) if lam_y is None else lam_y(k)
        if ly <= 0 or lam_x <= 0:
            continue
        r = ly / lam_x
        if r >= 1:
            raise ValueError(f"stratum {k}: Y/X ratio {r:.3f} >= 1")
        inf = g[ly * g.N >= min_exp]
        if len(inf) == 0:
            continue
        t = pd.DataFrame({
            "stratum": "|".join(map(str, k if isinstance(k, tuple) else (k,))),
            "zy": (inf.y.values == 0),
            "p0": (1.0 - r) ** inf.x.values,
            "p0i": (1.0 + r) ** -(inf.x.values + 1.0),
            "lam_y": ly, "lam_x": lam_x, "r": r, "expY": ly * inf.N.values,
        }, index=inf.index)
        if rng is not None:
            t["zt"] = rng.binomial(inf.x.values.astype(np.int64), r) == 0
        parts.append(t)
    if not parts:
        return pd.DataFrame(columns=["stratum", "zy", "p0", "p0i", "lam_y", "lam_x", "r", "expY"])
    return pd.concat(parts)


def f_of(zy_mean, z0_mean):
    if z0_mean >= 1:
        return float("nan")
    return max(0.0, (zy_mean - z0_mean) / (1.0 - z0_mean))


def estimate(t, null="p0", seed=0, boot=N_BOOT):
    """Pooled Y-null fraction with a bootstrap 95% CI over cells. null: 'p0' (exact), 'zt' (one thinning draw), or
    'p0i' (stricter negative binomial null)."""
    n = len(t)
    if n == 0:
        return {"n_inf": 0, "zY": float("nan"), "z_null": float("nan"), "f": float("nan"),
                "lo": float("nan"), "hi": float("nan")}
    zy = t.zy.values.astype(float)
    z0 = t[null].values.astype(float)
    out = {"n_inf": int(n), "zY": float(zy.mean()), "z_null": float(z0.mean()), "f": f_of(zy.mean(), z0.mean())}
    rng = np.random.default_rng(seed)
    fb = np.empty(boot)
    for b in range(boot):
        i = rng.integers(0, n, n)
        fb[b] = f_of(zy[i].mean(), z0[i].mean())
    out["lo"], out["hi"] = (float(v) for v in np.nanpercentile(fb, [2.5, 97.5]))
    return out


def wilson(k, n, z=1.959964):
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return float(max(0.0, c - h)), float(min(1.0, c + h))
