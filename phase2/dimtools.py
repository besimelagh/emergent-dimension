"""
dimtools.py - measuring the effective dimension of discrete structures.

Phase 2 of the "emergent dimension from growth" project. Everything here is
plain numpy so it runs anywhere. Three estimators:

  * Hausdorff (volume) dimension   N(r) ~ r^{d_H}
        N(r) = number of nodes within graph distance r of an origin.
  * Spectral dimension              P(s) ~ s^{-d_s/2}
        P(s) = probability that a lazy random walk is back at its start
        after s steps.
  * Myrheim-Meyer dimension          for causal sets (points + causal order)
        found by matching the fraction of causally related pairs to the
        exact Minkowski-space value f(d).

Graphs are stored in "ELL" form: an (N, kmax) table of neighbour indices,
padded with the index N, which points to an extra always-zero slot. Every
graph-based function takes that table, so the growth models of Phase 3 only
need to produce one.
"""

import math
import numpy as np


# ---------------------------------------------------------------------------
# Graph construction
# ---------------------------------------------------------------------------

def ell_from_edges(n_nodes, edges):
    """Undirected edge list (E, 2) -> padded neighbour table (N, kmax), degrees."""
    edges = np.asarray(edges, dtype=np.int64)
    src = np.concatenate([edges[:, 0], edges[:, 1]])
    dst = np.concatenate([edges[:, 1], edges[:, 0]])
    order = np.argsort(src, kind="stable")
    src, dst = src[order], dst[order]
    deg = np.bincount(src, minlength=n_nodes)
    kmax = int(deg.max())
    starts = np.concatenate([[0], np.cumsum(deg)[:-1]])
    slot = np.arange(len(src)) - starts[src]
    nbr = np.full((n_nodes, kmax), n_nodes, dtype=np.int64)
    nbr[src, slot] = dst
    return nbr, deg


def periodic_lattice(d, L):
    """Hypercubic lattice Z_L^d with periodic boundaries (a d-torus)."""
    n = L ** d
    idx = np.arange(n)
    coords = np.array(np.unravel_index(idx, (L,) * d))
    nbr = np.empty((n, 2 * d), dtype=np.int64)
    for a in range(d):
        for j, step in enumerate((1, -1)):
            c = coords.copy()
            c[a] = (c[a] + step) % L
            nbr[:, 2 * a + j] = np.ravel_multi_index(c, (L,) * d)
    deg = np.full(n, 2 * d, dtype=np.int64)
    return nbr, deg


def sierpinski_gasket(level):
    """Sierpinski gasket graph of given level (side 2^level, corners degree 2).

    Built by the standard recursion: three copies of level k-1 placed at
    (0,0), (2^(k-1),0), (0,2^(k-1)) in skew coordinates, shared corners merged.
    """
    pts = {(0, 0): 0, (1, 0): 1, (0, 1): 2}
    edges = {(0, 1), (0, 2), (1, 2)}
    for k in range(1, level + 1):
        h = 2 ** (k - 1)
        inv = {v: p for p, v in pts.items()}
        new_pts, new_edges = {}, set()

        def node(p):
            if p not in new_pts:
                new_pts[p] = len(new_pts)
            return new_pts[p]

        for ox, oy in ((0, 0), (h, 0), (0, h)):
            for a, b in edges:
                pa, pb = inv[a], inv[b]
                u = node((pa[0] + ox, pa[1] + oy))
                v = node((pb[0] + ox, pb[1] + oy))
                new_edges.add((min(u, v), max(u, v)))
        pts, edges = new_pts, new_edges
    nbr, deg = ell_from_edges(len(pts), np.array(sorted(edges)))
    corners = [pts[(0, 0)], pts[(2 ** level, 0)], pts[(0, 2 ** level)]]
    return nbr, deg, corners


# ---------------------------------------------------------------------------
# Estimators on graphs
# ---------------------------------------------------------------------------

def ball_sizes(nbr, origin, r_max):
    """N(r) for r = 0..r_max: nodes within graph distance r (breadth-first)."""
    n = nbr.shape[0]
    seen = np.zeros(n + 1, dtype=bool)
    seen[n] = True                     # padding slot is never a real node
    seen[origin] = True
    frontier = np.array([origin])
    counts = [1]
    for _ in range(r_max):
        cand = np.unique(nbr[frontier].ravel())
        frontier = cand[~seen[cand]]
        seen[frontier] = True
        counts.append(counts[-1] + len(frontier))
        if len(frontier) == 0:
            break
    return np.arange(len(counts)), np.array(counts, dtype=float)


def return_probability(nbr, deg, origins, s_max):
    """P(s), s = 0..s_max, for the lazy random walk, averaged over origins.

    Lazy walk: stay with probability 1/2, otherwise step to a uniformly chosen
    neighbour. Laziness removes the even/odd oscillation on bipartite graphs.
    Update rule: p_new(i) = p(i)/2 + (1/2) sum_{j ~ i} p(j)/deg(j).
    """
    n = nbr.shape[0]
    origins = np.atleast_1d(origins)
    m = len(origins)
    p = np.zeros((n + 1, m))           # row n is the zero padding slot
    p[origins, np.arange(m)] = 1.0
    inv_deg = np.concatenate([1.0 / deg, [0.0]])[:, None]
    out = np.empty(s_max + 1)
    out[0] = 1.0
    for s in range(1, s_max + 1):
        flux = p * inv_deg
        hop = flux[nbr].sum(axis=1)    # (n, m)
        p[:n] = 0.5 * p[:n] + 0.5 * hop
        out[s] = p[origins, np.arange(m)].mean()
    return np.arange(s_max + 1), out


def return_probability_exact(nbr, deg, s_values):
    """P(s) averaged over ALL origins, exactly, from the spectrum.

    The lazy walk matrix is similar to the symmetric matrix
    (I + D^-1/2 A D^-1/2)/2, so  (1/N) tr P^s = (1/N) sum_k lambda_k^s.
    Dense eigendecomposition: fine up to a few thousand nodes.
    """
    n = nbr.shape[0]
    A = np.zeros((n + 1, n + 1))
    rows = np.repeat(np.arange(n), nbr.shape[1])
    A[rows, nbr.ravel()] = 1.0
    A = A[:n, :n]
    isq = 1.0 / np.sqrt(deg)
    lam = 0.5 * (1.0 + np.linalg.eigvalsh(isq[:, None] * A * isq[None, :]))
    lam = np.clip(lam, 0.0, 1.0)
    s_values = np.asarray(s_values, dtype=float)
    return np.array([np.mean(lam ** s) for s in s_values])


# ---------------------------------------------------------------------------
# Compressed (CSR) graphs: for irregular graphs with hubs, where a padded
# neighbour table would be mostly padding.
# ---------------------------------------------------------------------------

class Graph:
    """Undirected graph in CSR form: neighbours of i are indices[indptr[i]:indptr[i+1]]."""

    def __init__(self, n_nodes, edges):
        edges = np.asarray(edges, dtype=np.int64).reshape(-1, 2)
        edges = edges[edges[:, 0] != edges[:, 1]]
        edges = np.unique(np.sort(edges, axis=1), axis=0)
        src = np.concatenate([edges[:, 0], edges[:, 1]])
        dst = np.concatenate([edges[:, 1], edges[:, 0]])
        order = np.argsort(src, kind="stable")
        self.n = n_nodes
        self.indices = dst[order]
        self.deg = np.bincount(src, minlength=n_nodes)
        self.indptr = np.concatenate([[0], np.cumsum(self.deg)])
        self.edges = edges

    def neighbours_of(self, nodes):
        """All neighbours of a set of nodes, concatenated (with repeats)."""
        starts, lens = self.indptr[nodes], self.deg[nodes]
        total = int(lens.sum())
        offs = np.repeat(starts - np.concatenate([[0], np.cumsum(lens)[:-1]]), lens)
        return self.indices[offs + np.arange(total)]

    def subgraph_prefix(self, n_keep):
        """Graph on nodes 0..n_keep-1 (for growth models, the graph at time n_keep)."""
        keep = (self.edges < n_keep).all(axis=1)
        return Graph(n_keep, self.edges[keep])

    def largest_component(self):
        """(Graph relabelled to its largest connected component, old ids)."""
        label = np.full(self.n, -1)
        comp = 0
        for start in range(self.n):
            if label[start] >= 0:
                continue
            label[start] = comp
            frontier = np.array([start])
            while len(frontier):
                nb = np.unique(self.neighbours_of(frontier))
                frontier = nb[label[nb] < 0]
                label[frontier] = comp
            comp += 1
        big = np.argmax(np.bincount(label))
        old = np.flatnonzero(label == big)
        new_id = np.full(self.n, -1)
        new_id[old] = np.arange(len(old))
        e = self.edges[(label[self.edges[:, 0]] == big)]
        return Graph(len(old), new_id[e]), old


def bfs_distances(g, origin):
    """Graph distance from origin to every node (-1 if unreachable)."""
    dist = np.full(g.n, -1)
    dist[origin] = 0
    frontier = np.array([origin])
    r = 0
    while len(frontier):
        r += 1
        nb = np.unique(g.neighbours_of(frontier))
        frontier = nb[dist[nb] < 0]
        dist[frontier] = r
    return dist


def ball_sizes_graph(g, origins, r_max):
    """N(r), r = 0..r_max, averaged over origins."""
    out = np.zeros(r_max + 1)
    for o in np.atleast_1d(origins):
        d = bfs_distances(g, o)
        d = d[d >= 0]
        out += np.cumsum(np.bincount(d, minlength=r_max + 1)[:r_max + 1])
    return np.arange(r_max + 1), out / len(np.atleast_1d(origins))


def return_probability_graph(g, origins, s_max):
    """Lazy-walk return probability P(s), averaged over origins (CSR version)."""
    origins = np.atleast_1d(origins)
    m = len(origins)
    p = np.zeros((g.n, m))
    p[origins, np.arange(m)] = 1.0
    inv_deg = (1.0 / g.deg)[:, None]
    seg = g.indptr[:-1]
    out = np.empty(s_max + 1)
    out[0] = 1.0
    for s in range(1, s_max + 1):
        hop = np.add.reduceat((p * inv_deg)[g.indices], seg, axis=0)
        p = 0.5 * p + 0.5 * hop
        out[s] = p[origins, np.arange(m)].mean()
    return np.arange(s_max + 1), out


def random_geometric_graph(n, d, mean_degree, rng):
    """n uniform points on the unit d-torus, joined when closer than r0.

    r0 is set so the expected degree is mean_degree. Neighbour search uses a
    grid of cells of side >= r0 in the first two coordinates.
    """
    unit_ball = math.pi ** (d / 2) / math.gamma(d / 2 + 1)
    r0 = (mean_degree / (n * unit_ball)) ** (1 / d)
    x = rng.random((n, d))
    gdim = min(d, 2)
    m = int(1 / r0)                       # cells per side, each >= r0 wide
    cell = np.floor(x[:, :gdim] * m).astype(int) % m
    cid = cell[:, 0] * (m if gdim == 2 else 1) + (cell[:, 1] if gdim == 2 else 0)
    order = np.argsort(cid)
    starts = np.searchsorted(cid[order], np.arange(m ** gdim + 1))
    members = [order[starts[c]:starts[c + 1]] for c in range(m ** gdim)]
    offsets = [(a, b) for a in (-1, 0, 1) for b in ((-1, 0, 1) if gdim == 2 else (0,))]
    edges = []
    for c in range(m ** gdim):
        ci, cj = (c // m, c % m) if gdim == 2 else (c, 0)
        A = members[c]
        if len(A) == 0:
            continue
        for a, b in offsets:
            nc = ((ci + a) % m) * (m if gdim == 2 else 1) + (((cj + b) % m) if gdim == 2 else 0)
            if nc < c:
                continue                  # each cell pair once
            B = members[nc]
            if len(B) == 0:
                continue
            diff = np.abs(x[A][:, None, :] - x[B][None, :, :])
            diff = np.minimum(diff, 1 - diff)                 # periodic
            close = (diff ** 2).sum(axis=2) < r0 ** 2
            i, j = np.nonzero(close)
            if nc == c:
                keep = i < j
                i, j = i[keep], j[keep]
            if len(i):
                edges.append(np.column_stack([A[i], B[j]]))
    return Graph(n, np.vstack(edges)), r0


# ---------------------------------------------------------------------------
# Turning curves into dimensions
# ---------------------------------------------------------------------------

def local_slope(x, y, n_points=60):
    """d ln y / d ln x on a log-spaced subset of x (x > 0)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    keep = (x > 0) & (y > 0)
    x, y = x[keep], y[keep]
    grid = np.unique(np.round(np.geomspace(x[0], x[-1], n_points)).astype(int))
    sel = np.searchsorted(x, grid)
    sel = np.unique(sel[sel < len(x)])
    lx, ly = np.log(x[sel]), np.log(y[sel])
    return x[sel], np.gradient(ly, lx)


def hausdorff_local(r, N):
    """Local volume dimension at integer radii: ln(N(r+1)/N(r-1)) / ln((r+1)/(r-1)).

    A symmetric difference on the integer points themselves; more accurate at
    small r than differentiating a resampled curve.
    """
    r, N = np.asarray(r, float), np.asarray(N, float)
    i = np.arange(2, len(r) - 1)
    return r[i], np.log(N[i + 1] / N[i - 1]) / np.log(r[i + 1] / r[i - 1])


def extrapolate_inverse(x, d_local, x_lo, x_hi, order=2):
    """Fit d(x) = d_inf + a/x (+ b/x^2) on [x_lo, x_hi]; return d_inf, spread.

    Discreteness corrections on regular lattices are a power series in 1/x,
    so extrapolating in 1/x removes the bias from probing only finite scales.
    The spread is the largest difference between the full-window fit and fits
    on its lower and upper halves: a rough systematic error, not a
    statistical one.
    """
    w = (x >= x_lo) & (x <= x_hi)
    xs, ds = x[w], d_local[w]

    def fit(xx, dd):
        A = np.vstack([xx ** -k for k in range(order + 1)]).T
        return np.linalg.lstsq(A, dd, rcond=None)[0][0]

    full = fit(xs, ds)
    mid = np.sqrt(x_lo * x_hi)
    lo, hi = xs <= mid, xs >= mid
    halves = [fit(xs[h], ds[h]) for h in (lo, hi) if h.sum() >= order + 3]
    spread = max(abs(h - full) for h in halves) if halves else float("nan")
    return full, spread


def compare_growth_laws(n, l):
    """Typical distance l(n): fit a ln n + b (small world) and a n^x + b.

    Returns (residual of log fit, residual of power fit, best x). The power
    law's exponent x = 1/d_H.
    """
    n, l = np.asarray(n, float), np.asarray(l, float)
    A = np.vstack([np.log(n), np.ones_like(n)]).T
    res_log = float(np.sum((A @ np.linalg.lstsq(A, l, rcond=None)[0] - l) ** 2))
    best = (np.inf, float("nan"))
    for x in np.linspace(0.02, 1.5, 1481):
        A = np.vstack([n ** x, np.ones_like(n)]).T
        coef = np.linalg.lstsq(A, l, rcond=None)[0]
        if coef[0] <= 0:
            continue
        r = float(np.sum((A @ coef - l) ** 2))
        if r < best[0]:
            best = (r, x)
    return res_log, best[0], best[1]


def loglog_fit(x, y, x_lo, x_hi):
    """Straight-line slope of ln y vs ln x on [x_lo, x_hi].

    Right for self-similar structures, whose local slope oscillates
    log-periodically: the window should then span whole periods.
    """
    x, y = np.asarray(x, float), np.asarray(y, float)
    w = (x >= x_lo) & (x <= x_hi) & (y > 0)
    return np.polyfit(np.log(x[w]), np.log(y[w]), 1)[0]


# ---------------------------------------------------------------------------
# Causal sets: Myrheim-Meyer dimension
# ---------------------------------------------------------------------------

def mm_ordering_fraction(d):
    """Exact expected fraction of related pairs in a d-dim Minkowski diamond.

    f(d) = Gamma(d+1) Gamma(d/2) / (2 Gamma(3d/2)). Checks: f(2)=1/2, f(4)=1/10.
    """
    return math.exp(math.lgamma(d + 1) + math.lgamma(d / 2)
                    - math.lgamma(3 * d / 2)) / 2


def mm_dimension(fraction, lo=1.01, hi=12.0):
    """Invert f(d) = fraction by bisection (f decreases with d)."""
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if mm_ordering_fraction(mid) > fraction:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def sprinkle_diamond(n, d, rng):
    """n points uniform in the causal diamond between (0,0..) and (1,0..).

    d = spacetime dimension (1 time + d-1 space), c = 1.
    """
    pts = []
    while sum(len(p) for p in pts) < n:
        t = rng.random(4 * n)
        x = rng.random((4 * n, d - 1)) - 0.5
        r = np.linalg.norm(x, axis=1)
        ok = r <= np.minimum(t, 1 - t)
        pts.append(np.column_stack([t[ok], x[ok]]))
    return np.vstack(pts)[:n]


def ordering_fraction(points, chunk=256):
    """Fraction of unordered pairs that are causally related (|dt| > |dx|)."""
    t, x = points[:, 0], points[:, 1:]
    n = len(points)
    related = 0
    for i in range(0, n, chunk):
        dt = np.abs(t[i:i + chunk, None] - t[None, :])
        dx = np.linalg.norm(x[i:i + chunk, None, :] - x[None, :, :], axis=2)
        related += np.count_nonzero(dt > dx)      # diagonal: 0 > 0 is False
    return related / (n * (n - 1))                # each pair counted twice
