#!/usr/bin/env python3
"""Step 5: unit tests of the arithmetic behind the screen and the simulation. Every test raises on failure.

1. KM support sets: the number of attainable values on [0, 1] for n = 1 to 25 equals Table 2 of Qin, Sasinowska
   and Leemis (2023); for n <= 16 the floating-point sets equal sets built from exact fractions; every KM value
   from simulated data (ties and censoring) lies in the support for its cohort size.
2. Kaplan-Meier estimates and Greenwood standard errors of survsim.py equal those of statsmodels (SurvfuncRight).
3. Cox estimates and model-based standard errors of survsim.py (Breslow and Efron ties, with and without strata)
   equal those of statsmodels (PHReg).
4. The two bounds used by the screen hold on simulated data: Var(S) >= S(1 - S)/n for KM estimates, and
   SE(log HR) >= 2/sqrt(D) for Cox fits with D events, including profile-likelihood half-widths.
5. Number parsing, rounding and time-label parsing on fixed examples, and the screen on small hand-built records.

Output: results/unit_tests.json (the tests run, their counts, and the package versions), or the path given as the
first argument.
"""
import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.duration.survfunc import SurvfuncRight

import rules
import survsim as ss
from common import RES, km_support, parse_num, parse_time_days, unpad, greenwood_floor, z_for

# Qin, Sasinowska and Leemis, The American Statistician (2023), doi:10.1080/00031305.2022.2070279, Table 2:
# |chi_n|, the number of support values on [0, 1], for n = 1, ..., 25
QSL_TABLE2 = [2, 3, 5, 8, 15, 25, 49, 83, 134, 205, 409, 681, 1361, 2307, 3597, 5088, 10175, 16711, 33421, 55211,
              76889, 115397, 230793, 383753, 536994]
SEED = 20261228


def test_support_sizes():
    for n, want in enumerate(QSL_TABLE2, start=1):
        got = len(km_support(n)) + 1      # the table counts 0 as a support value
        assert got == want, f"n={n}: {got} support values, Table 2 gives {want}"
    return len(QSL_TABLE2)


def test_support_exact(nmax=16):
    sup = {Fraction(1)}
    for n in range(2, nmax + 1):
        sup |= {x * Fraction(n - 1, n) for x in sup}
        fl = km_support(n)
        ex = np.array(sorted(float(x) for x in sup))
        assert len(fl) == len(ex), f"n={n}: float support {len(fl)} values, exact {len(ex)}"
        assert np.max(np.abs(fl - ex)) < 1e-12, f"n={n}: float and exact supports differ"
    return nmax - 1


def test_support_contains_simulated(rng, reps=3000):
    checked = 0
    for _ in range(reps):
        n = int(rng.integers(2, 26))
        t = rng.integers(1, 8, n).astype(float)            # coarse times: many ties
        e = (rng.random(n) < 0.7).astype(int)
        _, s, _ = ss.km_fit(t, e)
        sup = km_support(n)
        for v in s:
            if v > 0:
                assert np.min(np.abs(sup - v)) < 1e-12, f"KM value {v} not in the support for n={n}"
                checked += 1
    return checked


def test_km_vs_statsmodels(rng, reps=400):
    compared = 0
    for _ in range(reps):
        n = int(rng.integers(5, 300))
        t = np.ceil(rng.exponential(100, n))
        e = (rng.random(n) < rng.uniform(0.3, 1.0)).astype(int)
        if e.sum() == 0:
            continue
        ut, s, gw = ss.km_fit(t, e)
        sf = SurvfuncRight(t, e)
        assert np.array_equal(ut, sf.surv_times), "event times differ"
        assert np.max(np.abs(s - sf.surv_prob)) < 1e-12, "KM estimates differ"
        with np.errstate(invalid="ignore"):
            se = s * np.sqrt(gw)
        ok = np.isfinite(sf.surv_prob_se) & (s > 0)
        assert np.max(np.abs(se[ok] - sf.surv_prob_se[ok])) < 1e-10, "Greenwood standard errors differ"
        compared += len(ut)
    return compared


def test_cox_vs_statsmodels(rng, reps=120):
    compared = 0
    for i in range(reps):
        n = int(rng.integers(20, 200))
        x = (rng.random(n) < 0.5).astype(float)
        t = np.ceil(rng.exponential(12 * np.exp(-0.4 * x)))      # months: ties
        e = (rng.random(n) < 0.8).astype(int)
        strata = rng.integers(0, 2, n) if i % 2 else None
        for ties in ("breslow", "efron"):
            b, se = ss.cox_fit(t, e, x, strata=strata, ties=ties)
            kw = dict(status=e, ties=ties)
            if strata is not None:
                kw["strata"] = strata
            r = PHReg(t, x[:, None], **kw).fit()
            assert abs(b - r.params[0]) < 1e-6, f"Cox estimate differs ({ties}): {b} vs {r.params[0]}"
            assert abs(se - r.bse[0]) < 1e-6, f"Cox SE differs ({ties}): {se} vs {r.bse[0]}"
            compared += 1
    return compared


def test_bounds(rng, reps=2000):
    km_checked, cox_checked = 0, 0
    for _ in range(reps):
        n = int(rng.integers(2, 60))
        t = np.ceil(rng.exponential(10, n))
        e = (rng.random(n) < rng.uniform(0.2, 1.0)).astype(int)
        ut, s, gw = ss.km_fit(t, e)
        for si, g in zip(s, gw):
            if 0 < si < 1:
                assert si * si * g >= si * (1 - si) / n - 1e-12, "Greenwood variance below S(1-S)/n"
                km_checked += 1
    z = z_for(95)
    for i in range(300):
        n = int(rng.integers(6, 80))
        x = (np.arange(n) % 2).astype(float)
        t = np.ceil(rng.exponential(10 * np.exp(-0.5 * x)))
        e = (rng.random(n) < 0.8).astype(int)
        d = e.sum()
        if d == 0 or e[x == 1].sum() == 0 or e[x == 0].sum() == 0:
            continue
        for ties in ("breslow", "efron"):
            b, se = ss.cox_fit(t, e, x, ties=ties)
            if not np.isfinite(b) or abs(b) > 10:
                continue
            assert se >= 2 / np.sqrt(d) - 1e-12, "Cox SE below 2/sqrt(D)"
            lo, hi = ss.cox_profile_ci(b, se, t, e, x, z, ties=ties)
            assert min(b - lo, hi - b) >= 2 * z / np.sqrt(d) - 1e-9, "profile half-width below 2z/sqrt(D)"
            cox_checked += 1
    return km_checked, cox_checked


def test_greenwood_floor_wilson():
    """The floor with n + z^2 admits Wilson score intervals for crude proportions k/n."""
    z = z_for(95)
    checked = 0
    for n in range(2, 501):
        for k in range(1, n):
            p = k / n
            c = (p + z * z / (2 * n)) / (1 + z * z / n)
            h = z / (1 + z * z / n) * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
            lo, hi = c - h, c + h
            assert (hi - lo) / (2 * z) >= greenwood_floor((p, p), n, z) - 1e-12, f"Wilson k={k} n={n} below floor"
            checked += 1
    return checked


def test_parsing():
    assert parse_num("12.50") == (12.5, 2)
    assert parse_num("NA") is None and parse_num("99999") is None and parse_num("1,234") == (1234.0, 0)
    assert unpad((53.0, 1), (7.0, 1), (86.0, 1)) == ((53.0, 0), (7.0, 0), (86.0, 0))
    assert unpad((53.5, 1), (7.0, 1), (86.0, 1)) == ((53.5, 1), (7.0, 1), (86.0, 1))
    assert parse_time_days("12 months") == 365.25 and parse_time_days("Year 2") == 730.5
    assert parse_time_days("6 months and 12 months") is None
    assert ss.rnd(0.125, 2) == "0.13" and ss.rnd(2.5, 0) == "3" and ss.rnd(-1.25, 1) == "-1.3"
    return 9


def _record(cells, unit="percentage of participants", n=3, titles=("12 months", "24 months"), disp="95% Confidence Interval"):
    ms = [ss.rate_measure("Overall Survival Rate", unit, ["A"], list(titles), {"A": cells})]
    ms[0]["dispersionType"] = disp
    return ss.make_record("NCT00000000", ms, {"A": n})


def test_screen_examples():
    cases = [
        (_record([("40", "10", "90"), ("33.3", "1", "77")], n=3), {"grid"}),                 # 40% not attainable for 3
        (_record([("66.7", "5", "95"), ("33.3", "1", "77")], n=3), set()),                   # attainable values
        (_record([("2", "0", "15"), ("1", "0", "12")], n=10), {"range"}),                    # below 1/N
        (_record([("40", "38", "42"), ("30", "20", "40")], n=20), {"greenwood"}),           # too narrow for N=20
        (_record([("40", "10", "70"), ("55", "20", "80")], n=20), {"monotone"}),            # rises over time
        (_record([("60", "65", "80"), ("40", "20", "60")], n=200), {"interval"}),           # estimate below lower
        (_record([("0.62", "0.51", "0.71"), ("0.41", "0.30", "0.52")], n=100), {"unit"}),   # proportions as percent
        (_record([("62", "51", "71"), ("41", "30", "52")], unit="proportion of participants", n=100), {"unit"}),
    ]
    for rec, want in cases:
        fl, _ = rules.screen_record(rec)
        got = {f["rule"] for f in fl if f["tier"] == "impossible"}
        assert got == want, f"expected {want}, got {got}: {fl}"
    # Cox information bound: HR 0.70 (0.60, 0.82) needs about 400 events; 100 participants listed
    m = ss.median_measure("Overall Survival", ["A", "B"], {"A": ("10.1", "8.0", "12.5"), "B": ("13.0", "11.0", "15.2")},
                          analyses=[ss.hr_analysis(["A", "B"], "0.70", "0.60", "0.82")])
    fl, _ = rules.screen_record(ss.make_record("NCT00000001", [m], {"A": 50, "B": 50}))
    assert {f["rule"] for f in fl} == {"hr_info"}, fl
    fl, _ = rules.screen_record(ss.make_record("NCT00000001", [m], {"A": 300, "B": 300}))
    assert not fl, fl
    return len(cases) + 2


def main():
    rng = np.random.default_rng(SEED)
    out = {}
    out["support_sizes_n1_25_match_table2"] = test_support_sizes()
    out["support_exact_fraction_sets_n2_16"] = test_support_exact()
    out["simulated_km_values_in_support"] = test_support_contains_simulated(rng)
    out["km_greenwood_points_vs_statsmodels"] = test_km_vs_statsmodels(rng)
    out["cox_fits_vs_statsmodels"] = test_cox_vs_statsmodels(rng)
    km_b, cox_b = test_bounds(rng)
    out["greenwood_bound_points"] = km_b
    out["cox_information_bound_fits"] = cox_b
    out["wilson_intervals_above_floor"] = test_greenwood_floor_wilson()
    out["parsing_examples"] = test_parsing()
    out["screen_examples"] = test_screen_examples()
    for k, v in out.items():
        print(f"PASS {k}: {v}")
    import platform, scipy, statsmodels
    versions = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                    statsmodels=statsmodels.__version__)
    print("versions:", versions)
    dest = Path(sys.argv[1]) if len(sys.argv) > 1 else RES / "unit_tests.json"
    dest.write_text(json.dumps(dict(status="all passed", checks=out, versions=versions), indent=1))


if __name__ == "__main__":
    main()
