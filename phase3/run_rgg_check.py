"""
run_rgg_check.py - the last Phase 2 check: irregular graphs.

Random geometric graphs (RGG): n random points on the unit d-torus, joined
when closer than r0, with r0 set for mean degree 20. Node degrees vary
(roughly Poisson), unlike lattices. The right answer is still d.

Three estimators:
  * Hausdorff from ball growth N(r) on one large graph
  * Hausdorff from size scaling: typical distance <l> ~ n^(1/d) at fixed
    mean degree. This is the estimator Phase 3 will lean on for growing
    graphs, so it must be validated here.
  * Spectral from the lazy-walk return probability

Writes rgg_results.json. Runtime ~10 minutes.
"""

import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "phase2"))
import dimtools as D  # noqa: E402

rng = np.random.default_rng(20261210)
MEAN_DEG = 20
out = {"checks": [], "curves": {}}


def check(name, measured, unc, exact, method):
    tol = max(2 * unc, 0.05)
    ok = abs(measured - exact) <= tol
    out["checks"].append(dict(name=name, family="random geometric graph",
                              measured=round(measured, 4), uncertainty=round(unc, 4),
                              exact=exact, deviation=round(measured - exact, 4),
                              tolerance=round(tol, 4), passed=bool(ok), method=method))
    print(f"  {'PASS' if ok else 'FAIL'}  {name:<34} {measured:.3f} +- {unc:.3f}  exact {exact}", flush=True)


def mean_distance(g, n_origins, rng):
    origins = rng.choice(g.n, n_origins, replace=False)
    return np.mean([D.bfs_distances(g, o).mean() for o in origins])


for d, n_big, sizes in ((2, 100_000, [6250, 12500, 25000, 50000, 100000]),
                        (3, 200_000, [12500, 25000, 50000, 100000, 200000])):
    print(f"{d}D random geometric graphs", flush=True)
    t0 = time.time()
    g, r0 = D.random_geometric_graph(n_big, d, MEAN_DEG, rng)
    g, _ = g.largest_component()
    hops_half = int(0.5 / r0)                 # graph steps across half the box, roughly

    # Ball growth, averaged over origins; stay below half the box.
    origins = rng.choice(g.n, 16, replace=False)
    r, N = D.ball_sizes_graph(g, origins, hops_half)
    xr, dh_local = D.hausdorff_local(r, N)
    r_hi = 0.6 * hops_half
    dh, dh_err = D.extrapolate_inverse(xr, dh_local, 3, r_hi, order=2)
    check(f"{d}D RGG, Hausdorff (ball growth)", dh, dh_err, d,
          f"n={g.n}, mean degree {MEAN_DEG}, 16 origins, r in [3, {r_hi:.0f}]")
    out["curves"][f"dh_{d}D"] = [[float(a), float(b)] for a, b in zip(xr, dh_local) if a <= r_hi]

    # Spectral: per-axis spread of the lazy walk ~ sqrt(s r0^2 / (2(d+2))) must stay < 1/8.
    s_max = int((1 / 8) ** 2 * 2 * (d + 2) / r0 ** 2)
    s, P = D.return_probability_graph(g, rng.choice(g.n, 4, replace=False), s_max)
    xs, sl = D.local_slope(s[1:], P[1:])
    ds_local = -2 * sl
    ds, ds_err = D.extrapolate_inverse(xs, ds_local, s_max / 8, s_max, order=2)
    check(f"{d}D RGG, spectral", ds, ds_err, d,
          f"n={g.n}, 4 origins, s <= {s_max}, 1/s^2 extrapolation")
    out["curves"][f"ds_{d}D"] = [[float(a), float(b)] for a, b in zip(xs, ds_local)]

    # Size scaling: <l>(n) at fixed mean degree; local exponent between sizes.
    ls = []
    for n in sizes:
        gi, _ = D.random_geometric_graph(n, d, MEAN_DEG, rng)[0].largest_component()
        ls.append(mean_distance(gi, 8, rng))
    ls = np.array(ls)
    # <l> = a n^(1/d) + b : the offset b (a few hops) biases the raw log slope,
    # so fit the three-parameter form on all sizes.
    best = None
    for inv in np.linspace(0.05, 1.0, 1901):
        A = np.vstack([np.array(sizes) ** inv, np.ones(len(sizes))]).T
        coef, res, *_ = np.linalg.lstsq(A, ls, rcond=None)
        err = float(np.sum((A @ coef - ls) ** 2))
        if best is None or err < best[0]:
            best = (err, inv)
    inv = best[1]
    raw = np.polyfit(np.log(sizes), np.log(ls), 1)[0]
    check(f"{d}D RGG, Hausdorff (size scaling)", 1 / inv, abs(1 / inv - 1 / raw) / 2, d,
          f"sizes {sizes[0]}..{sizes[-1]}; fit <l> = a n^(1/d) + b; error = half the gap to the raw log-slope fit")
    out["curves"][f"size_{d}D"] = [[float(a), float(b)] for a, b in zip(sizes, ls)]
    print(f"    ({time.time() - t0:.0f}s)", flush=True)

n_pass = sum(c["passed"] for c in out["checks"])
out["summary"] = f"{n_pass}/{len(out['checks'])} checks passed"
print(out["summary"])
(HERE / "rgg_results.json").write_text(json.dumps(out, indent=1))
