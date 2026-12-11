# Phase 2: dimension estimators, checked against known answers

Needs only Python 3 and numpy.

    python run_phase2.py      # ~1-2 minutes; writes results.json and report.html

| File | What it is |
|---|---|
| `dimtools.py` | The library: graph builders, spectral / Hausdorff / Myrheim-Meyer estimators |
| `run_phase2.py` | Runs all 13 checks and builds the report |
| `report_template.html` | Report layout; `run_phase2.py` fills in the data |
| `results.json`, `report.html` | Output of the last run |

## Checkpoint result (2026-12-09): 13/13 passed

| Test case | Measured | Exact |
|---|---|---|
| Lattices 1D-4D, spectral | 1.0000, 2.0000, 3.0000, 4.005 ± 0.009 | 1, 2, 3, 4 |
| Lattices 1D-4D, Hausdorff | 1.0000, 2.0000, 3.0002, 4.003 ± 0.003 | 1, 2, 3, 4 |
| Sierpinski gasket, spectral | 1.365 ± 0.009 | 2 ln3/ln5 = 1.3652 |
| Sierpinski gasket, Hausdorff | 1.5849 | ln3/ln2 = 1.5850 |
| Causal sets in 2D/3D/4D Minkowski | 2.005, 2.995, 4.000 (± 0.005-0.012) | 2, 3, 4 |

## Lessons that carry into Phase 3

1. **Small scales lie.** Local dimension at small r or s is biased by the
   discreteness of the graph; in 4D the bias needs corrections up to 1/r^3.
   Always extrapolate, and always state the fitting window.
2. **Large scales lie too.** Once a walk or ball feels the edge of a finite
   graph, the dimension estimate drifts. Stay well below that scale.
3. **Self-similar structures oscillate.** On fractals the local dimension
   wiggles log-periodically; fit over whole periods.
4. **Spectral and Hausdorff dimension can differ.** On the gasket they do
   (1.365 vs 1.585). A growth model must report both.
5. **One causal set is noisy** (±0.02-0.05 for 2000 points). Average many runs.

Not yet tested: irregular graphs (varying degree), such as random geometric graphs.
