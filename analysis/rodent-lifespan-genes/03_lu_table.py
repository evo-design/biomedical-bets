"""Read Table S2 of Lu et al. 2022: genes passing the published rule per tissue, the number of observations implied by
the BH-adjusted p values of the Spearman sheets, and genes passing BH < 0.05 in the phylogenetic independent contrast
(PIC) sheets. Output: results/lu_table.tsv."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402
from common import DL, Q, RES, RHO, TISSUES, write_tsv  # noqa: E402


def p_from_rho(r, n):
    r = np.clip(r, -0.999999, 0.999999)
    return 2 * stats.t.sf(np.abs(r * np.sqrt((n - 2) / (1 - r ** 2))), n - 2)


def fit_n(r, p_obs, adjust):
    """Number of observations whose t-approximation p values (BH-adjusted if asked) best match the published ones."""
    ok = (p_obs > 1e-12) & (p_obs < 0.999)
    best = (np.inf, None)
    for n in range(5, 301):
        p = p_from_rho(r, n)
        if adjust:
            p = stats.false_discovery_control(p)
        err = np.median(np.abs(np.log10(p[ok]) - np.log10(p_obs[ok])))
        if err < best[0]:
            best = (err, n)
    return best[1], best[0]


x = pd.ExcelFile(DL / "lu2022_mmc3.xlsx")
rows = []
for t in TISSUES:
    s = x.parse(t)
    s.columns = ["gene", "rho", "q"]
    s = s.dropna()
    pic = x.parse(f"{t}.PIC")
    pic.columns = ["gene", "rho", "p"]
    pic = pic.dropna()
    n_s, err_s = fit_n(s["rho"].values, s["q"].values, adjust=True)
    n_p, err_p = fit_n(pic["rho"].values, pic["p"].values, adjust=False)
    qp = stats.false_discovery_control(pic["p"].values)
    rows.append(dict(tissue=t, n_genes=len(s), hits=int(((s["rho"].abs() > RHO) & (s["q"] < Q)).sum()),
                     pos=int(((s["rho"] > RHO) & (s["q"] < Q)).sum()), neg=int(((s["rho"] < -RHO) & (s["q"] < Q)).sum()),
                     fitted_n_spearman=n_s, fit_err_spearman=err_s,
                     pic_n_genes=len(pic), pic_bh05=int((qp < 0.05).sum()), pic_frac_p05=float((pic["p"] < 0.05).mean()),
                     fitted_n_pic=n_p, fit_err_pic=err_p))
write_tsv(pd.DataFrame(rows), RES / "lu_table.tsv")
print(pd.DataFrame(rows).to_string())
