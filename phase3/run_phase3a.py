"""
run_phase3a.py - Phase 3a: what dimension does the simplex ladder grow?

For each rule, 3 independent runs (seeds) grown to N_MAX vertices. Measured:

  1. Typical distance <l>(n) on the graph at times n = 1k ... 64k.
     Finite dimension d_H:  <l> ~ n^(1/d_H)  (power law)
     Small world:           <l> ~ ln n       (d_H infinite)
     Both forms are fitted and the better one reported.
  2. Ball growth N(r) on the final graph -> local Hausdorff dimension.
  3. Lazy-walk return probability on the final graph -> local spectral
     dimension. The stationary value deg/2E (a finite-size floor) is
     subtracted first, as on the gasket in Phase 2.

Writes phase3a_results.json. Runtime ~15-25 minutes.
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
import growth as G    # noqa: E402

N_MAX = 64_000
SIZES = [1000, 2000, 4000, 8000, 16000, 32000, 64000]
SEEDS = [1, 2, 3]
S_MAX = 1000
DS_WINDOW = (30, 300)

MODELS = [
    # key,               label,                                 D,                    walk
    ("global_D1", "Global, D=1 (random tree)",                   1,                    None),
    ("global_D2", "Global, D=2 (up to triangles)",               2,                    None),
    ("global_D3", "Global, D=3 (up to tetrahedra)",              3,                    None),
    ("local1_D1", "Local walk 1, D=1",                           1,                    1),
    ("local1_D2", "Local walk 1, D=2",                           2,                    1),
    ("local1_D3", "Local walk 1, D=3",                           3,                    1),
    ("local4_D3", "Local walk 4, D=3",                            3,                    4),
    ("local16_D3", "Local walk 16, D=3",                         3,                    16),
    ("local64_D3", "Local walk 64, D=3",                         3,                    64),
    ("stair_global", "Staircase D=1,2,3, global",                G.staircase(2000, 8000), None),
    ("stair_local1", "Staircase D=1,2,3, local walk 1",          G.staircase(2000, 8000), 1),
]


def typical_distance(g, rng, k=8):
    return float(np.mean([D.bfs_distances(g, o).mean()
                          for o in rng.choice(g.n, k, replace=False)]))


def compare_growth_laws(n, l):
    """Fit <l> = a ln n + b and <l> = a n^x + b; return both residuals and x."""
    n, l = np.asarray(n, float), np.asarray(l, float)
    A = np.vstack([np.log(n), np.ones_like(n)]).T
    res_log = float(np.sum((A @ np.linalg.lstsq(A, l, rcond=None)[0] - l) ** 2))
    best = (np.inf, None)
    for x in np.linspace(0.02, 1.5, 1481):
        A = np.vstack([n ** x, np.ones_like(n)]).T
        coef = np.linalg.lstsq(A, l, rcond=None)[0]
        if coef[0] <= 0:
            continue
        r = float(np.sum((A @ coef - l) ** 2))
        if r < best[0]:
            best = (r, x)
    return res_log, best[0], best[1]


def spectral_curve(g, rng, n_origins=8):
    origins = rng.choice(g.n, n_origins, replace=False)
    s, P = D.return_probability_graph(g, origins, S_MAX)
    floor = np.mean(g.deg[origins]) / g.deg.sum()      # stationary pi_i = deg_i / 2E
    Pc = P - floor
    keep = Pc > 3 * floor                                 # stay above the finite-size floor
    s_ok = s[1:][keep[1:]]
    xs, sl = D.local_slope(s_ok, Pc[1:][keep[1:]], 50)
    return xs, -2 * sl


def window_mean(x, y, lo, hi):
    w = (x >= lo) & (x <= hi)
    return float(np.mean(y[w])) if w.any() else float("nan")


results = {"config": dict(N_MAX=N_MAX, SIZES=SIZES, SEEDS=SEEDS, S_MAX=S_MAX,
                          DS_WINDOW=DS_WINDOW), "models": {}}
rng = np.random.default_rng(20261210)

for key, label, Dsched, walk in MODELS:
    t0 = time.time()
    runs = []
    for seed in SEEDS:
        full = D.Graph(N_MAX, G.simplex_ladder(N_MAX, Dsched, walk, seed=seed))
        ls = [typical_distance(full.subgraph_prefix(n), rng) for n in SIZES]
        res_log, res_pow, x = compare_growth_laws(SIZES, ls)
        xs, ds_local = spectral_curve(full, rng)
        r_max = int(min(3 * ls[-1], 20000))
        r, Nr = D.ball_sizes_graph(full, rng.choice(full.n, 4, replace=False), r_max)
        Nr = Nr[Nr > 0]
        xr, dh_local = D.hausdorff_local(np.arange(len(Nr)), Nr)
        runs.append(dict(
            seed=seed, mean_distance=ls, res_log=res_log, res_pow=res_pow, power_x=x,
            ds_curve=[[float(a), float(b)] for a, b in zip(xs, ds_local)],
            ds_window=window_mean(xs, ds_local, *DS_WINDOW),
            dh_curve=[[float(a), float(b)] for a, b in
                      zip(xr[::max(1, len(xr) // 60)], dh_local[::max(1, len(xr) // 60)])],
            max_degree=int(full.deg.max()), mean_degree=float(full.deg.mean())))
    # summary over seeds
    ls_all = np.array([r["mean_distance"] for r in runs])
    law_log = sum(r["res_log"] < r["res_pow"] for r in runs)
    xs_pow = np.array([r["power_x"] for r in runs])
    ds_w = np.array([r["ds_window"] for r in runs])
    summary = dict(
        label=label,
        growth_law="logarithmic (small world)" if law_log >= 2 else "power law",
        runs_preferring_log=int(law_log),
        dH_size_scaling=float(np.mean(1 / xs_pow)), dH_size_scaling_sd=float(np.std(1 / xs_pow, ddof=1)),
        ds_window=float(np.nanmean(ds_w)), ds_window_sd=float(np.nanstd(ds_w, ddof=1)),
        mean_distance_mean=ls_all.mean(axis=0).tolist(),
        mean_degree=float(np.mean([r["mean_degree"] for r in runs])),
        max_degree=int(np.max([r["max_degree"] for r in runs])))
    results["models"][key] = dict(summary=summary, runs=runs)
    print(f"{label:<34} {summary['growth_law']:<26} "
          f"dH(size)={summary['dH_size_scaling']:.2f}+-{summary['dH_size_scaling_sd']:.2f}  "
          f"ds[{DS_WINDOW[0]}-{DS_WINDOW[1]}]={summary['ds_window']:.2f}+-{summary['ds_window_sd']:.2f}  "
          f"<l>(64k)={ls_all.mean(axis=0)[-1]:.0f}  ({time.time() - t0:.0f}s)", flush=True)

# Staircase: does the measured dimension follow the schedule? Measure the
# graph at the end of each stage.
print("Staircase stages", flush=True)
results["staircase"] = {}
for key, walk in (("stair_global", None), ("stair_local1", 1)):
    full = D.Graph(N_MAX, G.simplex_ladder(N_MAX, G.staircase(2000, 8000), walk, seed=1))
    stages = []
    for n, stage in ((2000, "D=1 (vertices only)"), (8000, "D=2 (edges allowed)"),
                     (N_MAX, "D=3 (triangles allowed)")):
        g = full.subgraph_prefix(n)
        xs, ds_local = spectral_curve(g, rng)
        stages.append(dict(n=n, stage=stage, mean_distance=typical_distance(g, rng),
                           ds_curve=[[float(a), float(b)] for a, b in zip(xs, ds_local)],
                           ds_window=window_mean(xs, ds_local, *DS_WINDOW)))
        print(f"  {key} n={n:<6} {stage:<24} <l>={stages[-1]['mean_distance']:.1f} "
              f"ds={stages[-1]['ds_window']:.2f}", flush=True)
    results["staircase"][key] = stages

(HERE / "phase3a_results.json").write_text(json.dumps(results))
print("wrote phase3a_results.json")
