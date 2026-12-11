"""
run_phase3b.py - Phase 3b: growth that closes loops, in 2D and 3D.

Scans target valence kappa x surface tension beta, 3 seeds each, grown to
N_MAX points. For each run:

  closed_up        did the structure seal itself into a sphere? (at what size)
  boundary_frac    fraction of points still on the boundary at the end.
                   A flat d-dimensional ball has a vanishing fraction
                   (~ n^(-1/d)); crumpled or hyperbolic growth keeps it O(1).
  valence          realized interior valence (2D: triangles per vertex,
                   flat = 6; 3D: tetrahedra per edge, flat ~ 5.10)
  growth law       typical distance <l>(n): power law n^(1/d_H) or log n
  max degree       detects hubs (a star is not space)

Writes phase3b_results.json. Runtime ~10-15 minutes.
"""

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "phase2"))
import dimtools as D   # noqa: E402
import closure2d       # noqa: E402
import closure3d       # noqa: E402

N_MAX = 32_000
SIZES = [1000, 2000, 4000, 8000, 16000, 32000]
SEEDS = [1, 2, 3]
BETAS = [None, 4.0, 2.0, 1.0, 0.0]          # None = greedy (infinite tension)
SCANS = {
    "2D": dict(grow=lambda k, b, s: closure2d.grow_disk(N_MAX, k, b, s, SIZES),
               kappas=[5.0, 5.5, 5.9, 6.0, 6.1, 6.5, 7.0], flat=6.0,
               valence_key="interior_valence"),
    "3D": dict(grow=lambda k, b, s: closure3d.grow_ball(N_MAX, k, b, s, SIZES, max_steps=40 * N_MAX),
               kappas=[5.0, 5.1, 5.5, 6.0, 6.5, 7.0], flat=5.10,
               valence_key="interior_valence"),
}
rng = np.random.default_rng(20261211)


def typical_distance(g, k=6):
    return float(np.mean([D.bfs_distances(g, o).mean()
                          for o in rng.choice(g.n, k, replace=False)]))


def boundary_count(dim, r):
    return r["boundary"] if dim == "2D" else r["boundary_vertices"]


results = {"config": dict(N_MAX=N_MAX, SIZES=SIZES, SEEDS=SEEDS,
                          BETAS=[("inf" if b is None else b) for b in BETAS]), "scans": {}}
for dim, cfg in SCANS.items():
    rows = []
    for kappa in cfg["kappas"]:
        for beta in BETAS:
            t0 = time.time()
            runs = []
            for seed in SEEDS:
                r = cfg["grow"](kappa, beta, seed)
                val = r[cfg["valence_key"]]
                run = dict(seed=seed, n=int(r["n"]), closed_up=bool(r["closed_up"]),
                           boundary_frac=boundary_count(dim, r) / r["n"],
                           valence=float(val.mean()) if len(val) else float("nan"),
                           max_degree=int(np.bincount(r["edges"].ravel()).max()))
                if dim == "3D":
                    run["moves"] = r["moves"]
                    run["manifold_errors"] = int(r["manifold_errors"])
                if not r["closed_up"] and r["n"] >= N_MAX:
                    ls = [typical_distance(D.Graph(s, r["edges"][:r["marks"][s]])) for s in SIZES]
                    res_log, res_pow, x = D.compare_growth_laws(SIZES, ls)
                    run.update(mean_distance=ls, prefers_log=bool(res_log < res_pow), power_x=x)
                runs.append(run)
            grown = [u for u in runs if "mean_distance" in u]
            closed = [u for u in runs if u["closed_up"]]
            row = dict(
                kappa=kappa, beta="inf" if beta is None else beta,
                closed_runs=len(closed),
                closed_size=float(np.mean([u["n"] for u in closed])) if closed else None,
                boundary_frac=float(np.mean([u["boundary_frac"] for u in runs])),
                valence=float(np.nanmean([u["valence"] for u in runs])),
                max_degree=int(max(u["max_degree"] for u in runs)),
                log_runs=sum(u["prefers_log"] for u in grown), grown_runs=len(grown),
                dH=(float(np.mean([1 / u["power_x"] for u in grown])) if grown else None),
                dH_sd=(float(np.std([1 / u["power_x"] for u in grown], ddof=1)) if len(grown) > 1 else None),
                mean_distance=(np.mean([u["mean_distance"] for u in grown], axis=0).tolist() if grown else None),
                runs=runs)
            # one-word verdict
            if len(closed) >= 2:
                row["verdict"] = "closes into a sphere"
            elif row["max_degree"] > 0.2 * N_MAX:
                row["verdict"] = "star (one hub)"
            elif grown and row["log_runs"] >= 2:
                row["verdict"] = "small world (d = inf)"
            elif grown:
                row["verdict"] = f"finite d_H ~ {row['dH']:.1f}"
            else:
                row["verdict"] = "stalled"
            rows.append(row)
            bstr = "inf" if beta is None else beta
            print(f"{dim} kappa={kappa:<4} beta={bstr:<4} {row['verdict']:<24} "
                  f"bnd={row['boundary_frac']:.3f} val={row['valence']:.2f} "
                  f"maxdeg={row['max_degree']} ({time.time() - t0:.0f}s)", flush=True)
    results["scans"][dim] = dict(flat_valence=cfg["flat"], rows=rows)

(HERE / "phase3b_results.json").write_text(json.dumps(results))
print("wrote phase3b_results.json")
