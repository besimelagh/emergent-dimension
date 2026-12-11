"""
growth.py - growth rules that start from a single point.

The "simplex ladder" rule is the discrete version of the integration
staircase  point -> segment -> triangle -> tetrahedron:

    start:   one vertex (a 0-simplex)
    step t:  pick an existing simplex sigma with at most D vertices,
             add a new vertex v, and join v to every vertex of sigma.
             sigma + v is a new simplex one dimension higher.

    D = 1: bases are single vertices -> every step adds an edge -> a tree
    D = 2: bases may be edges        -> triangles appear
    D = 3: bases may be triangles    -> tetrahedra appear

D can change with time (a "staircase schedule"), which puts the
dimension-raising step into the rule by hand. Whether the *measured*
dimension then follows the schedule is the question.

How the base simplex is chosen sets locality:
    walk=None   global: uniform over all allowed simplices (anywhere)
    walk=L      local: a walker takes L random steps on the graph (it never
                restarts), and the base is chosen among simplices that
                contain the walker's vertex. New growth stays near old growth.

Edges always join the new vertex to older ones, so the graph on vertices
0..n-1 is exactly the graph at time n: one run gives the whole history.
"""

import random
from itertools import combinations

import numpy as np

MAX_BASE = 3          # largest base simplex ever used (triangles)


def simplex_ladder(n, D=3, walk=None, seed=0):
    """Grow n vertices. D: int or function t -> int. Returns edge array (E, 2)."""
    rnd = random.Random(seed)
    sched = D if callable(D) else (lambda t, D=D: D)

    adj = [[]]                                 # adjacency lists (for the walker)
    by_size = {1: [(0,)], 2: [], 3: []}        # all simplices, by vertex count
    at_vertex = [[(0,)]]                       # simplices containing each vertex
    edges = []
    w = 0                                      # walker position

    for v in range(1, n):
        dmax = sched(v)
        if walk is None:
            sizes = [k for k in range(1, dmax + 1) if by_size[k]]
            total = sum(len(by_size[k]) for k in sizes)
            pick = rnd.randrange(total)
            for k in sizes:
                if pick < len(by_size[k]):
                    base = by_size[k][pick]
                    break
                pick -= len(by_size[k])
        else:
            for _ in range(walk):
                if adj[w]:
                    w = rnd.choice(adj[w])
            options = [s for s in at_vertex[w] if len(s) <= dmax]
            base = rnd.choice(options)

        adj.append([])
        at_vertex.append([])
        for u in base:
            edges.append((u, v))
            adj[u].append(v)
            adj[v].append(u)
        # every face of (base + v) that contains v becomes a simplex
        for k in range(0, len(base) + 1):
            for tau in combinations(base, k):
                face = tau + (v,)
                if len(face) <= MAX_BASE:
                    by_size[len(face)].append(face)
                    for u in face:
                        at_vertex[u].append(face)
    return np.array(edges, dtype=np.int64)


def staircase(t1, t2):
    """D = 1 until vertex t1, then 2 until t2, then 3."""
    return lambda t: 1 if t < t1 else (2 if t < t2 else 3)
