"""
closure3d.py - 3D growth that closes loops (Phase 3b).

The structure is always a triangulated 3-ball: tetrahedra glued face to face.
Its boundary is a triangulated 2-sphere. Start: one tetrahedron. Each step
picks a boundary EDGE e = (a, b), whose two boundary triangles are (a, b, c)
and (a, b, d), and does one of:

    GROW    on one of those triangles, add a new vertex w and the
            tetrahedron (triangle + w)                         [new point]
    CLOSE   add the tetrahedron (a, b, c, d) filling the gap at e, joining
            the old vertices c and d                           [closes a loop]
            - "2-2": e becomes interior; boundary abc, abd -> acd, bcd
            - "3-1": if acd (or bcd) is already a boundary triangle, vertex a
              (or b) is sealed inside; boundary abc, abd, acd -> bcd

Parameters, as in 2D:

  kappa  target edge valence: CLOSE when e already has k-1 tetrahedra.
         Flat 3D space needs ~5.10 (= 2 pi / arccos(1/3)) regular tetrahedra
         around an edge, which is NOT an integer. Each edge gets
         floor(kappa) or ceil(kappa) at random, averaging kappa.
            kappa = 5  positive curvature: should close up (600-cell, 120 vertices)
            kappa = 6  negative curvature: hyperbolic
  beta   surface tension: a boundary edge with t tetrahedra is picked with
         weight exp(beta * t); None = always the most-filled edge.

Moves that would glue the complex to itself (create an edge or triangle that
already exists elsewhere) are refused; the step then GROWs instead.
"""

import math
import random

import numpy as np

from closure2d import Buckets


def _e(u, v):
    return (u, v) if u < v else (v, u)


def _t(u, v, w):
    return tuple(sorted((u, v, w)))


def grow_ball(n_target, kappa=5.1, beta=None, seed=0, checkpoints=(), max_steps=None):
    rnd = random.Random(seed)
    lo = math.floor(kappa)
    frac = kappa - lo

    thr = {}
    tcount = {}                 # edge -> tetrahedra around it
    btris = {}                  # boundary edge -> set of boundary triangles
    all_tris = set()            # every triangle ever made
    edges = []                  # creation order
    edge_set = set()
    bk = Buckets()              # boundary edges by tetrahedron count
    interior_valence = []

    def new_edge(u, v):
        e = _e(u, v)
        edge_set.add(e)
        edges.append(e)
        tcount[e] = 0
        thr[e] = lo + (1 if rnd.random() < frac else 0)

    def add_btri(tri):
        all_tris.add(tri)
        for e in (_e(tri[0], tri[1]), _e(tri[1], tri[2]), _e(tri[0], tri[2])):
            s = btris.setdefault(e, set())
            s.add(tri)
            if e not in bk.pos:
                bk.add(e, tcount[e])

    def remove_btri(tri):
        for e in (_e(tri[0], tri[1]), _e(tri[1], tri[2]), _e(tri[0], tri[2])):
            s = btris[e]
            s.discard(tri)
            if not s:
                del btris[e]
                bk.remove(e)
                interior_valence.append(tcount[e])

    def add_tet(a, b, c, d):
        for e in (_e(a, b), _e(a, c), _e(a, d), _e(b, c), _e(b, d), _e(c, d)):
            tcount[e] += 1
            if e in bk.pos:
                bk.move(e, tcount[e])

    # seed tetrahedron 0123
    for u in range(4):
        for v in range(u + 1, 4):
            new_edge(u, v)
    for tri in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
        add_btri(tri)
    add_tet(0, 1, 2, 3)
    n = 4
    marks = {}
    cps = sorted(checkpoints)
    ci = 0
    closed_up = False
    steps = 0
    moves = {"grow": 0, "2-2": 0, "3-1": 0, "refused": 0}

    while n < n_target:
        steps += 1
        if max_steps and steps > max_steps:
            break
        e = bk.sample(beta, rnd)
        a, b = e
        t1, t2 = tuple(btris[e])
        c = [x for x in t1 if x not in e][0]
        d = [x for x in t2 if x not in e][0]
        closed = False
        if tcount[e] + 1 >= thr[e]:
            acd, bcd = _t(a, c, d), _t(b, c, d)
            a_in = acd in btris.get(_e(c, d), ())
            b_in = bcd in btris.get(_e(c, d), ())
            if a_in and b_in:                     # boundary is a single tetrahedron
                closed_up = True
                break
            if a_in or b_in:                      # 3-1: seal vertex a (or b)
                keep = bcd if a_in else acd
                gone = acd if a_in else bcd
                if keep not in all_tris:
                    remove_btri(t1); remove_btri(t2); remove_btri(gone)
                    add_btri(keep)
                    add_tet(a, b, c, d)
                    moves["3-1"] += 1
                    closed = True
            elif _e(c, d) not in edge_set and acd not in all_tris and bcd not in all_tris:
                new_edge(c, d)                    # 2-2: fill the gap at e
                remove_btri(t1); remove_btri(t2)
                add_btri(acd); add_btri(bcd)
                add_tet(a, b, c, d)
                moves["2-2"] += 1
                closed = True
            if not closed:
                moves["refused"] += 1
        if not closed:                            # GROW on one of e's triangles
            tri = t1 if rnd.random() < 0.5 else t2
            w = n
            n += 1
            x, y, z = tri
            for u in tri:
                new_edge(u, w)
            remove_btri(tri)
            for nt in (_t(x, y, w), _t(y, z, w), _t(x, z, w)):
                add_btri(nt)
            add_tet(x, y, z, w)
            moves["grow"] += 1
            while ci < len(cps) and n >= cps[ci]:
                marks[cps[ci]] = len(edges)
                ci += 1

    # sanity: every boundary edge lies in exactly two boundary triangles
    bad = sum(1 for s in btris.values() if len(s) != 2)
    return dict(edges=np.array(edges, dtype=np.int64), marks=marks, closed_up=closed_up,
                n=n, boundary_vertices=len({v for e in btris for v in e}),
                interior_valence=np.array(interior_valence), moves=moves,
                manifold_errors=bad)
