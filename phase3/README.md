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
