# Emergent dimension from growth

**Question:** can a simple, local rule that starts from a single point grow a
structure whose measured dimension climbs 0 → 1 → 2 → 3 and then stops at 3?

This is a work-in-progress computational study, not a finished result. Every
number here comes from code in this repository and can be rerun with Python 3
and numpy alone.

How it started: an idea I had at 19, that dimensions grow the way repeated
integration does. Read [the story](STORY.md).

## Status

| Phase | What | Result |
|---|---|---|
| 2 | Build dimension estimators and test them on structures with known answers | **19/19 checks pass**: lattices 1D–4D, the Sierpinski gasket, causal sets in 2D–4D Minkowski space, random geometric graphs in 2D and 3D |
| 3a | First growth rule: each new point glued to one existing simplex (point → edge → triangle → tetrahedron) | **Never 3D.** Global growth is small-world (infinite dimension); local growth makes a line (dimension ≈ 1); a hand-made 1 → 2 → 3 schedule is not followed |
| 3b | Growth that can also close loops (join two old points); knobs: target valence k and surface tension β | **2D: flat space grows** (d_H = 2.06 ± 0.38), but only at k = 6 exactly with strong surface tension. **3D: no setting grows a 3D ball**: it either seals itself into a small sphere or leaves nearly every point on the surface |
| 3c | Add a second knob that controls when a point is sealed inside (as 3D dynamical triangulations use two couplings) | Next |

Phase 3a's probable explanation: graphs made by that rule always have tree-width
at most D, while anything that looks like 3D space at large scales needs
tree-width growing with its size. This is an argument from standard graph
theory, not yet a checked proof.

## Three ways of measuring dimension

- **Hausdorff:** how the number of points within distance r grows, N(r) ∝ r^d_H.
- **Spectral:** how often a random walker returns to its start, P(s) ∝ s^(−d_s/2).
- **Myrheim–Meyer:** for causal sets, from the fraction of causally related pairs.

The two first can disagree (on the Sierpinski gasket: 1.585 vs 1.365), so both
are always reported.

## Layout

| Folder | Contents |
|---|---|
| [`phase2/`](phase2) | `dimtools.py` (estimators and graph tools), validation run, report |
| [`phase3/`](phase3) | `growth.py` (3a rule), `closure2d.py` / `closure3d.py` (3b rules), checks, experiments, `report.html` (3a) and `report3b.html` (3b) |

Open `phase2/report.html` and `phase3/report.html` in a browser for the charts and tables.

## Running

    cd phase2 && python run_phase2.py          # ~2 min
    cd phase3 && python run_rgg_check.py       # ~6 min
    cd phase3 && python run_phase3a.py         # ~25 min
    cd phase3 && python make_report.py
    cd phase3 && python run_phase3b.py         # ~10 min
    cd phase3 && python make_report3b.py

## Related work

- J. Ambjørn, J. Jurkiewicz, R. Loll, *Spectral dimension of the universe*, arXiv:hep-th/0505113
- S. Carlip, *Dimension and dimensional reduction in quantum gravity*, arXiv:1705.05417
- G. Bianconi, C. Rahmede, *Network geometry with flavor*, arXiv:1511.04539
- Z. Wu, G. Menichetti, C. Rahmede, G. Bianconi, *Emergent complex network geometry*, arXiv:1412.3405
- T. Konopka, F. Markopoulou, L. Smolin, *Quantum graphity*, arXiv:hep-th/0611197
- M. Tegmark, *On the dimensionality of spacetime*, arXiv:gr-qc/9702052
- O. Angel, *Growth and percolation on the uniform infinite planar triangulation*, arXiv:math/0208123
