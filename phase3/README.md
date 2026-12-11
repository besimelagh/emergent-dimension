# Phase 3a: the simplex ladder (first growth rule)

Needs Python 3 and numpy. Uses `../phase2/dimtools.py`.

    python run_rgg_check.py   # ~6 min: estimators on irregular graphs -> rgg_results.json
    python run_phase3a.py     # ~25 min: 11 rules x 3 seeds, 64k points -> phase3a_results.json
    python make_report.py     # -> report.html

| File | What it is |
|---|---|
| `growth.py` | The rule: each new point glued to one existing simplex (cap D; global or walker-local; optional staircase schedule) |
| `run_rgg_check.py` | Last Phase 2 check: random geometric graphs, 2D and 3D (6/6 pass) |
| `run_phase3a.py` | The experiment |
| `make_report.py` | Builds `report.html` |

## Result (2026-12-10)

- Global growth: small-world (typical distance ~ log N), so the Hausdorff dimension is infinite, for D = 1, 2, 3.
  Spectral curves keep rising in the measurable range: not converged.
- Local growth (walker 1 step): line-like, d_H ~ 1 and d_s ~ 1.1 for D = 1, 2, 3.
- Walker 4-64 steps: crossover, inconclusive at 64k points.
- Staircase D = 1 -> 2 -> 3 by hand: the measured dimension does not follow it.

Probable reason (unproven, check with a mathematician): every graph this rule makes is a
partial D-tree (tree-width <= D). Anything that looks like a 3D lattice at large scales
needs tree-width growing like n^(2/3). So no setting of this rule can grow 3D space.
Phase 3b needs rules that close loops: new simplices glued to existing vertices.

# Phase 3b: growth that closes loops

    python run_phase3b.py     # ~10 min: 2D and 3D scans over k x beta, 3 seeds -> phase3b_results.json
    python make_report3b.py   # -> report3b.html (labels and notes from notes3b.json)

| File | What it is |
|---|---|
| `closure2d.py` | Triangulated-disk growth: GROW (new point) or CLOSE (join two old points); target valence k, surface tension beta |
| `closure3d.py` | Tetrahedral-ball growth: GROW, 2-2 edge closure, 3-1 point sealing; target edge valence k, surface tension beta |

## Result (2026-12-11)

- 2D: flat disk (d_H = 2.06 +- 0.38, 2% of points on the boundary) only at k = 6 with beta = inf or 4.
  k < 6 closes into a sphere of n ~ 12/(6-k) points (Gauss-Bonnet; 12 = icosahedron at k = 5).
  k > 6 or weak surface tension: no finite dimension.
- 3D: no setting grows a 3D ball. k <= 5.1 seals points too eagerly (small 3-sphere, edges average
  4.0-4.4 tetrahedra instead of 5.1); k >= 5.5 almost never seals points (all on the surface; a star at beta = inf).
- Likely reason: in 3D, closing an edge and sealing a point are separate events, and the rule only
  targets edges. Next (3c): a second knob for point sealing.
