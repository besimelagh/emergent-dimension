"""
run_phase2.py - Phase 2 checkpoint: do the dimension estimators recover
known answers?

Test cases (all with exactly known dimension):
  1. Periodic hypercubic lattices, d = 1..4       d_s = d_H = d
  2. Sierpinski gasket                            d_H = ln3/ln2, d_s = 2 ln3/ln5
  3. Causal sets sprinkled in Minkowski diamonds  d_MM = d, d = 2..4

Writes results.json and report.html next to this file. Runtime ~2 minutes.
Usage:  python run_phase2.py
"""

import json
import math
import time
from pathlib import Path

import numpy as np

import dimtools as D

HERE = Path(__file__).parent
rng = np.random.default_rng(20261209)
results = {"checks": [], "curves": {}}


def check(name, family, measured, uncertainty, exact, method):
    deviation = measured - exact
    tol = max(2 * uncertainty, 0.01)
    ok = abs(deviation) <= tol
    results["checks"].append(dict(
        name=name, family=family, measured=round(measured, 4),
        uncertainty=round(uncertainty, 4), exact=round(exact, 4),
        deviation=round(deviation, 4), tolerance=round(tol, 4),
        passed=bool(ok), method=method))
    print(f"  {'PASS' if ok else 'FAIL'}  {name:<28} {measured:.4f} +- "
          f"{uncertainty:.4f}   exact {exact:.4f}")


def thin(x, y, n=80):
    """Downsample a curve for the report."""
    idx = np.unique(np.round(np.linspace(0, len(x) - 1, n)).astype(int))
    return [[float(x[i]), float(y[i])] for i in idx]


# --- 1. Lattices ---------------------------------------------------------------
print("Lattices")
LATTICES = {1: 1001, 2: 201, 3: 81, 4: 41}
for d, L in LATTICES.items():
    t0 = time.time()
    nbr, deg = D.periodic_lattice(d, L)
    # Longest walk that cannot feel the periodic wrap-around: the per-axis
    # spread sqrt(s/2d) must stay below (L/2)/4.
    s_max = int(2 * d * (L // 2) ** 2 / 16)
    s, P = D.return_probability(nbr, deg, 0, s_max)
    xs, slope = D.local_slope(s[1:], P[1:])
    ds_local = -2 * slope
    ds, ds_err = D.extrapolate_inverse(xs, ds_local, s_max / 8, s_max, order=2)

    r, N = D.ball_sizes(nbr, 0, L // 2)
    xr, dh_local = D.hausdorff_local(r, N)
    dh, dh_err = D.extrapolate_inverse(xr, dh_local, 3, xr[-1], order=3)

    check(f"{d}D lattice, spectral", "lattice", ds, ds_err, d,
          f"lazy walk, L={L}, s<={s_max}, 1/s^2 extrapolation")
    check(f"{d}D lattice, Hausdorff", "lattice", dh, dh_err, d,
          f"ball growth, L={L}, r<={L // 2}, 1/r^3 extrapolation")
    results["curves"][f"ds_{d}D"] = thin(xs, ds_local)
    results["curves"][f"dh_{d}D"] = thin(xr, dh_local)
    print(f"    ({time.time() - t0:.0f}s)")
    del nbr, deg

# --- 2. Sierpinski gasket ------------------------------------------------------
print("Sierpinski gasket")
DS_GASKET = 2 * math.log(3) / math.log(5)
DH_GASKET = math.log(3) / math.log(2)

nbr, deg, corners = D.sierpinski_gasket(8)
n = len(deg)
s = np.unique(np.round(np.geomspace(1, 5 ** 5, 400)))
# Subtract the stationary (lambda = 1) mode, 1/N: it is a finite-size floor.
P = D.return_probability_exact(nbr, deg, s) - 1.0 / n
# Self-similar: fit over whole periods (factor 5 in s for this fractal), all
# well below the finite-size crossover. Spread between windows = systematic.
windows = [(5, 5 ** 3), (5, 5 ** 4), (25, 5 ** 4)]
fits = [-2 * D.loglog_fit(s, P, lo, hi) for lo, hi in windows]
check("Gasket, spectral", "fractal", fits[1], max(fits) - min(fits), DS_GASKET,
      f"exact all-origin average via spectrum, level 8 ({n} nodes), "
      "fit over whole log-periods")
xs, slope = D.local_slope(s, P, 120)
results["curves"]["ds_gasket"] = [[float(a), float(-2 * b)]
                                  for a, b in zip(xs, slope) if a <= 5 ** 4]

nbr, deg, corners = D.sierpinski_gasket(10)
r, N = D.ball_sizes(nbr, corners[0], 2 ** 10)
ks = np.arange(1, 10)
ratios = np.array([math.log(N[2 ** (k + 1)] / N[2 ** k]) / math.log(2) for k in ks])
check("Gasket, Hausdorff", "fractal", ratios[-1], abs(ratios[-1] - ratios[-2]),
      DH_GASKET, f"ball growth between r=2^k and 2^(k+1), level 10 ({len(deg)} nodes)")
results["curves"]["dh_gasket"] = [[int(2 ** k), float(v)] for k, v in zip(ks, ratios)]
del nbr, deg

# --- 3. Causal sets ------------------------------------------------------------
print("Causal sets (Myrheim-Meyer)")
N_POINTS, TRIALS = 2000, 20
for d in (2, 3, 4):
    est = np.array([D.mm_dimension(D.ordering_fraction(
        D.sprinkle_diamond(N_POINTS, d, rng))) for _ in range(TRIALS)])
    check(f"{d}D Minkowski, Myrheim-Meyer", "causal set", est.mean(),
          est.std(ddof=1) / math.sqrt(TRIALS), d,
          f"{TRIALS} sprinklings of {N_POINTS} points; error = standard error")
    results["curves"][f"mm_{d}D"] = [float(v) for v in est]
    results.setdefault("mm_single_sprinkling_scatter", {})[f"{d}D"] = \
        round(float(est.std(ddof=1)), 4)

# --- Output --------------------------------------------------------------------
n_pass = sum(c["passed"] for c in results["checks"])
results["summary"] = f"{n_pass}/{len(results['checks'])} checks passed"
print(results["summary"])
(HERE / "results.json").write_text(json.dumps(results, indent=1))

template = (HERE / "report_template.html").read_text(encoding="utf-8")
(HERE / "report.html").write_text(
    template.replace("/*__DATA__*/null", json.dumps(results)), encoding="utf-8")
print("wrote results.json and report.html")
