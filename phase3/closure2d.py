"""
closure2d.py - 2D growth that closes loops (Phase 3b).

The structure is always a triangulated disk: triangles glued edge to edge,
with a boundary cycle. Start: one triangle. Each step picks a boundary vertex
v, with boundary neighbours a and b, and does one of two moves:

    GROW   add a new vertex w and the triangle (v, b, w)       [new point]
    CLOSE  add the triangle (a, v, b), joining two OLD vertices [closes a loop]
           v leaves the boundary and becomes interior.

Two parameters:

  kappa  target valence. CLOSE happens when v already has k-1 triangles, so
         interior vertices end with exactly k triangles. A non-integer kappa
         gives each vertex floor/ceil at random, averaging kappa.
            k = 6  flat (triangular lattice)
            k < 6  positive curvature: should close into a sphere
            k > 6  negative curvature: hyperbolic, exponential growth

  beta   "surface tension": a boundary vertex with t triangles is picked with
         weight exp(beta * t). Vertices with many triangles sit in concave
         corners, so beta > 0 fills gaps before growing spikes.
            beta = 0      uniform choice (crumples: spikes keep sprouting)
            beta = None   greedy: always the most-filled corner

Phase 3a's rule could never join two old vertices, so its graphs were
tree-like. CLOSE is the new ingredient; beta decides how often it gets used.
"""

import math
import random

import numpy as np


class Buckets:
    """Boundary vertices grouped by triangle count, for weighted sampling."""

    def __init__(self):
        self.items = {}            # t -> list of vertices
        self.pos = {}              # vertex -> (t, index)

    def add(self, v, t):
        lst = self.items.setdefault(t, [])
        self.pos[v] = (t, len(lst))
        lst.append(v)

    def remove(self, v):
        t, i = self.pos.pop(v)
        lst = self.items[t]
        last = lst.pop()
        if last != v:
            lst[i] = last
            self.pos[last] = (t, i)
        if not lst:
            del self.items[t]

    def move(self, v, t_new):
        self.remove(v)
        self.add(v, t_new)

    def __len__(self):
        return len(self.pos)

    def sample(self, beta, rnd):
        if beta is None:
            lst = self.items[max(self.items)]
            return lst[rnd.randrange(len(lst))]
        ts = list(self.items)
        tmax = max(ts)
        w = [len(self.items[t]) * math.exp(beta * (t - tmax)) for t in ts]
        x = rnd.random() * sum(w)
        for t, wt in zip(ts, w):
            x -= wt
            if x <= 0:
                break
        lst = self.items[t]
        return lst[rnd.randrange(len(lst))]


def grow_disk(n_target, kappa=6.0, beta=None, seed=0, checkpoints=()):
    """Grow until n_target vertices, or until the surface closes into a sphere.

    Returns dict: edges (creation order), marks {n: edges when n vertices
    existed}, closed_up, boundary length, n, interior valences.
    """
    rnd = random.Random(seed)
    lo = math.floor(kappa)
    frac = kappa - lo

    def new_threshold():
        return lo + (1 if rnd.random() < frac else 0)

    nxt = {0: 1, 1: 2, 2: 0}
    prv = {1: 0, 2: 1, 0: 2}
    tris = [1, 1, 1]
    thr = [new_threshold() for _ in range(3)]
    adj = [{1, 2}, {0, 2}, {0, 1}]
    edges = [(0, 1), (1, 2), (0, 2)]
    bk = Buckets()
    for v in range(3):
        bk.add(v, 1)
    n = 3
    marks = {}
    cps = sorted(checkpoints)
    ci = 0
    closed_up = False
    interior = []

    def bump(u):
        tris[u] += 1
        if u in bk.pos:
            bk.move(u, tris[u])

    while n < n_target:
        v = bk.sample(beta, rnd)
        a, b = prv[v], nxt[v]
        L = len(bk)
        if tris[v] + 1 >= thr[v] and (L == 3 or b not in adj[a]):
            if L == 3:                    # the last gap: the surface is a sphere
                closed_up = True
                break
            adj[a].add(b); adj[b].add(a)
            edges.append((a, b))
            nxt[a], prv[b] = b, a
            del nxt[v], prv[v]
            bk.remove(v)
            tris[v] += 1
            interior.append(tris[v])
            bump(a); bump(b)
        else:
            w = n
            n += 1
            tris.append(1)
            thr.append(new_threshold())
            adj.append({v, b})
            adj[v].add(w); adj[b].add(w)
            edges.append((v, w)); edges.append((b, w))
            nxt[v], prv[w], nxt[w], prv[b] = w, v, b, w
            bk.add(w, 1)
            bump(v); bump(b)
            while ci < len(cps) and n >= cps[ci]:
                marks[cps[ci]] = len(edges)
                ci += 1
    return dict(edges=np.array(edges, dtype=np.int64), marks=marks,
                closed_up=closed_up, boundary=len(bk), n=n,
                interior_valence=np.array(interior))
