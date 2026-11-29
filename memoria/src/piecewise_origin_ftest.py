#!/usr/bin/env python3
"""
piecewise_origin_ftest.py

Continuous piecewise-linear regression constrained to pass through the
origin, with the number of segments chosen by sequential F-tests.

MODEL
    For n segments with breakpoints t_1 < ... < t_{n-1}:

        f(x) = b_0 x + sum_{k=1}^{n-1} c_k [ (x - t_k)_+ - (-t_k)_+ ]

    where (u)_+ = max(u, 0). Each hinge is offset by its own value at x = 0,
    so f(0) = 0 for every parameter choice, whether the data lie on one side
    of the origin or straddle it. f is continuous at every breakpoint, and
    segment j has slope b_0 + c_1 + ... + c_{j-1}.

    Free parameters: n slopes + (n - 1) breakpoints = 2n - 1. The option
    --slopes-only counts only the n slopes (as if breakpoints were known).

FITTING
    For fixed breakpoints the problem is linear least squares, so the RSS is
    profiled over the slopes and minimized over the breakpoints alone. The
    breakpoint search for each n combines:
      * an exact dynamic program over candidate breakpoints: every data
        position (approached from either side, so a point sitting on a
        breakpoint can belong to either segment), plus evenly spaced points
        inside each gap when the data are sparse. The cost-to-here is a
        piecewise quadratic in the fitted value at the current breakpoint,
        kept as the lower envelope of a set of quadratics (functional
        pruning, as in CPOP; Fearnhead, Maidstone & Letchford, 2019), with
        exact branch-and-bound pruning against the (n-1)-segment RSS. It
        returns the global optimum over the candidate set, which is complete
        when 2N <= --max-cand and subsampled otherwise;
      * insertion starts: the (n-1)-segment solution plus one new breakpoint
        at its best location inside each existing segment. Adding a hinge
        column can only lower the RSS, so RSS_n <= RSS_{n-1} is guaranteed
        and the nested F-test is well posed;
      * an equal-count partition and a few random feasible partitions.
    Every start is refined by coordinate descent: each breakpoint in turn is
    moved to the global RSS minimum along its admissible interval (a scan of
    every gap between data points, computed with cumulative sums, then
    bounded Brent refinement). The best distinct local minima then go
    through rounds of coordinate descent, a joint Nelder-Mead polish,
    relocation moves (remove one breakpoint, reinsert it anywhere) and joint
    searches over adjacent pairs of breakpoints, until nothing improves.

    In testing against exhaustive search (1 to 3 breakpoints, signal and
    pure-noise data, data straddling zero, all-negative x, tied x, weights)
    the result was never worse than the exhaustive optimum.

    Every segment must contain at least --min-pts data points (default 2).

MODEL SELECTION
    Starting from n = 1, the (n+1)-segment fit is compared with the
    n-segment fit using

        F = [(RSS_n - RSS_{n+1}) / (p_{n+1} - p_n)] / [RSS_{n+1} / (N - p_{n+1})]

    referred to F(p_{n+1} - p_n, N - p_{n+1}). n is incremented while the
    variance reduction is significant at level alpha. The selected model is
    the smallest n for which one more segment is not a significant
    improvement.

    The largest testable n is limited by residual degrees of freedom
    (N - p_n >= 1) and by --min-pts, so with breakpoints counted as
    parameters n cannot exceed N/2. (n = N, an interpolant through every
    point, leaves no residual degrees of freedom to test against.)

    Caveat: a breakpoint location is not identified under the null
    hypothesis (Davies, 1977, 1987), so the F reference distribution is an
    approximation and its p-values run too small. In simulations of
    straight lines through the origin with Gaussian noise, alpha = 0.05 gave
    false-positive rates of about 6% for N <= 100 and about 12% for N = 500.
    Spurious segments tend to enter with p just under alpha, often as short
    segments at the ends of the data; a smaller alpha or a larger --min-pts
    guards against this.

UNCERTAINTIES
    Standard errors are from the Gauss-Newton covariance of the full
    parameter vector (slopes and breakpoints) at the optimum, scaled by the
    residual variance, or taken from the supplied sigmas when
    --absolute-sigma is set. They are asymptotic.

USAGE
    python piecewise_origin_ftest.py data.csv               # x = col 0, y = col 1
    python piecewise_origin_ftest.py data.txt --xcol 2 --ycol 3 --sigma-col 4
    python piecewise_origin_ftest.py data.csv --alpha 0.01 --json fit.json
    python piecewise_origin_ftest.py --demo                 # synthetic example

    From Python:
        from piecewise_origin_ftest import select_segments, print_report
        res = select_segments(x, y, alpha=0.05)
        print_report(res)
        res["selected"]["vertices"]      # [(x, y), ...] bounding the segments
        res["selected"]["breakpoints"]   # breakpoint x, its SE, and f(x)
        res["selected"]["segments"]      # slopes, intercepts, data ranges
"""

import argparse
import json
import sys

import numpy as np
from scipy import optimize, stats


# --------------------------------------------------------------------------
# Basis functions
# --------------------------------------------------------------------------

def _hinge_cols(x, t):
    """Columns (x - t_k)_+ - (-t_k)_+ for breakpoints t; each is zero at x = 0."""
    t = np.atleast_1d(np.asarray(t, dtype=float))
    return np.maximum(x[:, None] - t[None, :], 0.0) - np.maximum(-t, 0.0)[None, :]


def design_matrix(x, t):
    """Design matrix [x, hinge(t_1), ..., hinge(t_{n-1})]."""
    x = np.asarray(x, dtype=float)
    t = np.atleast_1d(np.asarray(t, dtype=float))
    if t.size == 0:
        return x[:, None].copy()
    return np.column_stack([x, _hinge_cols(x, t)])


def evaluate(x, breakpoints, beta):
    """Evaluate the fitted function at x, given breakpoints and coefficients
    beta = [b_0, c_1, ..., c_{n-1}]."""
    x = np.atleast_1d(np.asarray(x, dtype=float))
    return design_matrix(x, breakpoints) @ np.asarray(beta, dtype=float)


# --------------------------------------------------------------------------
# Fitting machinery
# --------------------------------------------------------------------------

class _Problem:
    matrix = staticmethod(design_matrix)
    """Sorted, weighted data plus the breakpoint search routines."""

    def __init__(self, x, y, w, min_pts, grid):
        self.order = np.argsort(x, kind="stable")
        self.x = x[self.order]
        self.y = y[self.order]
        self.sw = np.sqrt(w[self.order])
        self.ys = self.y * self.sw
        self.N = self.x.size
        self.m = int(min_pts)
        self.grid = int(grid)
        j = np.nonzero(np.diff(self.x) > 0)[0]
        self.mids = 0.5 * (self.x[j] + self.x[j + 1])
        # scan positions: every distinct data value and every gap midpoint
        # (the RSS has kinks at data values, and minima often sit on them)
        self.scan = np.unique(np.concatenate([self.x, self.mids]))
        self.scale = max(float(np.ptp(self.x)), float(np.abs(self.x).max()), 1e-300)

    # ---- bookkeeping --------------------------------------------------
    def count_le(self, t):
        return np.searchsorted(self.x, t, side="right")

    def feasible(self, t):
        t = np.asarray(t, dtype=float)
        if t.size and np.any(np.diff(t) <= 0):
            return False
        c = np.concatenate(([0], self.count_le(t), [self.N]))
        return bool(np.all(np.diff(c) >= self.m))

    def admissible(self, left, right):
        """Interval [lo, hi] for a breakpoint between neighbours `left` and
        `right` (None = end of data) such that both resulting segments hold
        at least m points. Returns None if no such position exists."""
        a = 0 if left is None else int(self.count_le(left))
        b = self.N if right is None else int(self.count_le(right))
        i_lo, i_hi = a + self.m - 1, b - self.m
        if i_lo >= i_hi:
            return None
        lo, hi = self.x[i_lo], self.x[i_hi]
        if not lo < hi:
            return None
        return float(lo), float(np.nextafter(hi, -np.inf))

    def candidates(self, lo, hi):
        i0, i1 = np.searchsorted(self.scan, [lo, hi], side="left")
        c = np.concatenate(([lo], self.scan[i0:i1], [hi]))
        c = np.unique(c)
        if c.size > self.grid:
            idx = np.unique(np.round(np.linspace(0, c.size - 1, self.grid)).astype(int))
            c = c[idx]
        return c

    # ---- least squares --------------------------------------------------
    def solve(self, t):
        A = self.matrix(self.x, t) * self.sw[:, None]
        beta, *_ = np.linalg.lstsq(A, self.ys, rcond=None)
        r = self.ys - A @ beta
        return beta, float(r @ r)

    def _added_rss_fn(self, t_other):
        """Return g(c): RSS of the model with breakpoints t_other plus one
        extra breakpoint at each candidate c (vectorised by projection)."""
        B = self.matrix(self.x, t_other) * self.sw[:, None]
        U, s, _ = np.linalg.svd(B, full_matrices=False)
        tol = (s.max() if s.size else 0.0) * max(B.shape) * np.finfo(float).eps
        U = U[:, s > tol]
        yp = self.ys - U @ (U.T @ self.ys)
        yy = float(yp @ yp)
        step = max(1, int(4_000_000 // max(self.N, 1)))

        def g(c):
            c = np.atleast_1d(np.asarray(c, dtype=float))
            out = np.empty(c.size)
            for s0 in range(0, c.size, step):
                cc = c[s0:s0 + step]
                C = _hinge_cols(self.x, cc) * self.sw[:, None]
                Cp = C - U @ (U.T @ C)
                den = np.einsum("ij,ij->j", Cp, Cp)
                ref = np.einsum("ij,ij->j", C, C)
                num = Cp.T @ yp
                v = np.full(cc.size, yy)
                ok = den > 1e-12 * np.maximum(ref, 1e-300)
                v[ok] = yy - num[ok] ** 2 / den[ok]
                out[s0:s0 + step] = v
            return np.maximum(out, 0.0)

        # Fast scan. With sorted x every quantity above is a tail sum, so the
        # RSS for G candidates costs O((N + G) r) instead of O(N G r).
        # Candidates nearly collinear with the existing columns are computed
        # exactly, and callers re-check the best few with the exact g.
        w = self.sw ** 2
        x = self.x

        def tail(v):
            out = np.zeros((v.shape[0] + 1,) + v.shape[1:])
            out[:-1] = np.cumsum(v[::-1], axis=0)[::-1]
            return out

        Us = U * self.sw[:, None]
        ay = self.sw * yp
        T_w, T_wx, T_wxx = tail(w), tail(w * x), tail(w * x * x)
        T_a, T_ax = tail(ay), tail(ay * x)
        T_U, T_Ux = tail(Us), tail(Us * x[:, None])
        W_all, a_all, U_all = T_w[0], T_a[0], T_U[0]

        def fast(c):
            c = np.atleast_1d(np.asarray(c, dtype=float))
            i = np.searchsorted(x, c, side="right")
            d = np.maximum(-c, 0.0)
            Cy = T_ax[i] - c * T_a[i] - d * a_all
            UC = T_Ux[i] - c[:, None] * T_U[i] - d[:, None] * U_all[None, :]
            CC = ((T_wxx[i] - 2.0 * c * T_wx[i] + c * c * T_w[i])
                  - 2.0 * d * (T_wx[i] - c * T_w[i]) + d * d * W_all)
            den = CC - np.einsum("ij,ij->i", UC, UC)
            v = np.full(c.size, yy)
            ok = den > 1e-8 * np.maximum(CC, 1e-300)   # fast value good to ~1e-6 here
            v[ok] = yy - Cy[ok] ** 2 / den[ok]
            # nearly collinear with the existing columns: this subtraction is
            # unreliable, so evaluate those few candidates exactly
            bad = ~ok & (CC > 0)
            if bad.any():
                v[bad] = g(c[bad])
            return np.maximum(v, 0.0)

        g.fast = fast
        return g

    def _best_on_interval(self, g, lo, hi, n_check=5):
        """Global minimum of g on [lo, hi]: fast scan of every candidate, an
        exact re-check of the best few, then bounded Brent refinement."""
        c = self.candidates(lo, hi)
        v = g.fast(c)
        top = np.argpartition(v, n_check)[:n_check] if c.size > n_check else np.arange(c.size)
        ve = g(c[top])
        i = int(top[np.argmin(ve)])
        best_c, best_v = float(c[i]), float(ve.min())
        a = c[i - 1] if i > 0 else lo
        b = c[i + 1] if i < c.size - 1 else hi
        if b > a:
            r = optimize.minimize_scalar(lambda z: g(z)[0], bounds=(a, b), method="bounded",
                                         options={"xatol": 1e-10 * self.scale})
            if r.fun < best_v:
                best_c, best_v = float(r.x), float(r.fun)
        return best_c, best_v

    # ---- search ---------------------------------------------------------
    def descend(self, t, max_sweeps=100):
        """Coordinate descent: move each breakpoint to its best position."""
        t = np.array(t, dtype=float)
        _, cur = self.solve(t)
        for _ in range(max_sweeps):
            start = cur
            for k in range(t.size):
                left = t[k - 1] if k > 0 else None
                right = t[k + 1] if k < t.size - 1 else None
                iv = self.admissible(left, right)
                if iv is None:
                    continue
                c, _ = self._best_on_interval(self._added_rss_fn(np.delete(t, k)), *iv)
                trial = t.copy()
                trial[k] = c
                if not self.feasible(trial):
                    continue
                _, v = self.solve(trial)
                if v < cur:
                    t, cur = trial, v
            if start - cur <= 1e-12 * max(start, 1e-300):
                break
        return t, cur

    def polish(self, t, cur):
        """Joint Nelder-Mead refinement of all breakpoints."""
        if t.size == 0:
            return t, cur

        def obj(z):
            z = np.sort(z)
            if not self.feasible(z):
                return np.inf
            return self.solve(z)[1]

        steps = np.empty(t.size)
        for k in range(t.size):
            iv = self.admissible(t[k - 1] if k > 0 else None,
                                 t[k + 1] if k < t.size - 1 else None)
            width = (iv[1] - iv[0]) if iv is not None else 0.0
            steps[k] = 0.05 * width if width > 0 else 1e-6 * self.scale
        simplex = np.vstack([t] + [t + steps[k] * np.eye(t.size)[k] for k in range(t.size)])
        r = optimize.minimize(obj, t, method="Nelder-Mead",
                              options={"initial_simplex": simplex,
                                       "xatol": 1e-10 * self.scale,
                                       "fatol": 1e-13 * max(cur, 1e-300),
                                       "maxiter": 400 * t.size})
        if np.isfinite(r.fun) and r.fun < cur:
            return np.sort(r.x), float(r.fun)
        return t, cur

    def relocate(self, t, cur):
        """Remove each breakpoint in turn and reinsert it at its best location
        anywhere in the data (lets a breakpoint jump past its neighbours)."""
        improved = False
        for k in range(t.size):
            others = np.delete(t, k)
            g = self._added_rss_fn(others)
            edges = [None] + list(others) + [None]
            for j in range(len(edges) - 1):
                iv = self.admissible(edges[j], edges[j + 1])
                if iv is None:
                    continue
                c, _ = self._best_on_interval(g, *iv)
                trial = np.sort(np.append(others, c))
                if not self.feasible(trial):
                    continue
                v = self.solve(trial)[1]
                if v < cur * (1 - 1e-13):
                    t, cur, improved = trial, v, True
                    break
        return t, cur, improved

    def pair_moves(self, t, cur, outer=40):
        """Joint search over each adjacent pair of breakpoints: scan the first
        on a grid and optimise the second exactly for each position."""
        improved = False
        for k in range(t.size - 1):
            left = t[k - 1] if k > 0 else None
            right = t[k + 2] if k + 2 < t.size else None
            a = 0 if left is None else int(self.count_le(left))
            b = self.N if right is None else int(self.count_le(right))
            i_lo, i_hi = a + self.m - 1, b - 2 * self.m
            if i_lo >= i_hi or not self.x[i_lo] < self.x[i_hi]:
                continue
            c1s = self.candidates(float(self.x[i_lo]), float(np.nextafter(self.x[i_hi], -np.inf)))
            if c1s.size > outer:
                c1s = c1s[np.unique(np.round(np.linspace(0, c1s.size - 1, outer)).astype(int))]
            others = np.delete(t, [k, k + 1])
            best = (cur, None)
            for c1 in c1s:
                iv = self.admissible(c1, right)
                if iv is None:
                    continue
                c2, v = self._best_on_interval(self._added_rss_fn(np.append(others, c1)), *iv)
                if v < best[0]:
                    best = (v, (c1, c2))
            if best[1] is not None:
                trial = np.sort(np.concatenate([others, best[1]]))
                if self.feasible(trial):
                    v = self.solve(trial)[1]
                    if v < cur * (1 - 1e-13):
                        t, cur, improved = trial, v, True
        return t, cur, improved

    def deep_refine(self, t, cur, max_rounds=20):
        """Alternate coordinate descent, polish, relocation and pair moves
        until none of them lowers the RSS."""
        for _ in range(max_rounds):
            t, cur = self.descend(t)
            t2, v2 = self.polish(t, cur)
            if v2 < cur:
                t, cur = self.descend(t2)
            t, cur, imp1 = self.relocate(t, cur)
            t, cur, imp2 = self.pair_moves(t, cur)
            if not (imp1 or imp2):
                break
        return t, cur

    def insertion_starts(self, t_prev, n_keep):
        g = self._added_rss_fn(t_prev)
        edges = [None] + list(t_prev) + [None]
        best = []
        for j in range(len(edges) - 1):
            iv = self.admissible(edges[j], edges[j + 1])
            if iv is None:
                continue
            c, v = self._best_on_interval(g, *iv)
            best.append((v, c))
        best.sort(key=lambda z: z[0])
        starts = [np.sort(np.append(t_prev, c)) for _, c in best[:n_keep]]
        return [s for s in starts if self.feasible(s)]

    def _partition_to_t(self, sizes):
        idx = np.cumsum(sizes)[:-1]
        return 0.5 * (self.x[idx - 1] + self.x[idx])

    def equal_start(self, k):
        if (k + 1) * self.m > self.N:
            return None
        sizes = np.full(k + 1, self.N // (k + 1))
        sizes[: self.N % (k + 1)] += 1
        t = self._partition_to_t(sizes)
        return t if self.feasible(t) else None

    def random_start(self, k, rng, tries=50):
        extra = self.N - (k + 1) * self.m
        if extra < 0:
            return None
        for _ in range(tries):
            cuts = np.sort(rng.integers(0, extra + 1, size=k))
            sizes = np.diff(np.concatenate(([0], cuts, [extra]))) + self.m
            t = self._partition_to_t(sizes)
            if self.feasible(t):
                return t
        return None


def _lower_envelope(a, b, c, vscale=1.0, bound=None):
    """Indices of the quadratics a v^2 + b v + c (a >= 0) that attain the
    pointwise minimum somewhere on the real line, found by sweeping v from
    -inf to +inf and following each crossing to a lower quadratic.

    With `bound`, only the part of the envelope at or below `bound` is kept.
    In the DP the cost-to-here is a lower bound on the total cost, so
    pieces above an upper bound on the optimum can never be on the optimal
    path, and dropping them is exact (branch and bound)."""
    idx = np.arange(a.size)
    if bound is not None and a.size:
        with np.errstate(divide="ignore", invalid="ignore"):
            qmin = np.where(a > 0, c - b * b / (4.0 * a), np.where(b != 0, -np.inf, c))
        sel = qmin <= bound
        idx, a, b, c = idx[sel], a[sel], b[sel], c[sel]
    S = a.size
    if S <= 1:
        return idx
    cur = int(np.lexsort((c, -b, a))[0])          # lowest as v -> -inf
    pieces = []                                    # (quadratic, v_start, v_end)
    v0 = -np.inf
    # parabolas cross at most twice, so the envelope has <= 2S - 1 pieces
    for _ in range(2 * S):
        da, db, dc = a - a[cur], b - b[cur], c - c[cur]
        r = np.full(S, np.inf)
        lin = (da == 0) & (db < 0)                 # line that drops below
        r[lin] = -dc[lin] / db[lin]
        disc = db * db - 4.0 * da * dc
        qd = (da != 0) & (disc > 0)
        sq = np.sqrt(np.where(qd, disc, 0.0))
        qq = -0.5 * (db + np.where(db >= 0, sq, -sq))
        with np.errstate(divide="ignore", invalid="ignore"):
            root = np.where(db >= 0, qq / da, dc / qq)   # root where d goes + to -
        r[qd] = root[qd]
        r[cur] = np.inf
        eps = 1e-10 * ((abs(v0) if np.isfinite(v0) else 0.0) + vscale)
        r[~(r > v0 + eps)] = np.inf
        rmin = r.min()
        if not np.isfinite(rmin):
            break
        pieces.append((cur, v0, rmin))
        cand = np.nonzero(r <= rmin + 1e-10 * (abs(rmin) + vscale))[0]
        slope = 2.0 * a[cand] * rmin + b[cand]
        cur = int(cand[np.lexsort((a[cand], slope))[0]])
        v0 = rmin
    pieces.append((cur, v0, np.inf))
    if bound is None:
        return idx[np.unique([q for q, _, _ in pieces])]
    keep = []
    for q, v_s, v_e in pieces:
        if a[q] > 0:
            vs = min(max(-b[q] / (2.0 * a[q]), v_s), v_e)
            val = a[q] * vs * vs + b[q] * vs + c[q]
        elif b[q] != 0:
            if (b[q] > 0 and v_s == -np.inf) or (b[q] < 0 and v_e == np.inf):
                val = -np.inf
            else:
                val = b[q] * (v_s if b[q] > 0 else v_e) + c[q]
        else:
            val = c[q]
        if val <= bound:
            keep.append(q)
    return idx[np.unique(keep)] if keep else idx[:0]


class _KnotDP:
    """Exact dynamic program for the best continuous piecewise-linear fit
    through the origin with breakpoints restricted to a candidate set (each
    data position, approached from either side, so that a data point at a
    breakpoint can count toward either segment).

    The state is the fitted value v at the current breakpoint. For each
    breakpoint and segment count the optimal cost-to-here is a piecewise
    quadratic function of v, stored as the lower envelope of a set of
    quadratics (functional pruning, as in the CPOP algorithm of Fearnhead,
    Maidstone and Letchford, 2019). Layers are built on demand, one per
    added segment."""

    def __init__(self, prob, max_cand=400):
        self.prob = prob
        s = prob.scale
        x = prob.x / s
        w = prob.sw ** 2
        y = prob.y

        def cs(v):
            return np.concatenate(([0.0], np.cumsum(v)))

        self.Sw, self.Sx, self.Sxx = cs(w), cs(w * x), cs(w * x * x)
        self.Sy, self.Sxy, self.Syy = cs(w * y), cs(w * x * y), cs(w * y * y)
        N, m = prob.N, prob.m
        # Candidate breakpoints: every distinct data position twice (the data
        # point(s) there assigned to the left or to the right segment), plus,
        # when the data are sparse, evenly spaced interior points in each gap.
        xu = np.unique(prob.x)
        le = np.searchsorted(prob.x, xu, side="right")    # points <= x
        lt = np.searchsorted(prob.x, xu, side="left")     # points <  x
        pos, cnt, out = [xu, xu], [le, lt], [xu, np.nextafter(xu, -np.inf)]
        if xu.size > 1:
            q = int(min(7, max(0, (max_cand - 2 * xu.size) // (xu.size - 1))))
            if q:
                fr = np.arange(1, q + 1) / (q + 1)
                inner = (xu[:-1, None] + fr[None, :] * np.diff(xu)[:, None]).ravel()
                pos.append(inner)
                cnt.append(np.repeat(le[:-1], q))
                out.append(inner)
        pos, cnt, out = np.concatenate(pos), np.concatenate(cnt), np.concatenate(out)
        keep = (cnt >= m) & (N - cnt >= m) & (np.abs(pos) > 1e-12 * s)
        pos, cnt, out = pos[keep], cnt[keep], out[keep]
        o = np.lexsort((cnt, pos))
        pos, cnt, out = pos[o], cnt[o], out[o]
        if pos.size > max_cand:
            o = np.unique(np.round(np.linspace(0, pos.size - 1, max_cand)).astype(int))
            pos, cnt, out = pos[o], cnt[o], out[o]
        self.c = out            # breakpoint values to hand to the fitter
        self.cs = pos / s       # scaled positions used inside the DP
        self.cnt = cnt          # number of data points left of the breakpoint
        self.start = min(0.0, float(prob.x[0])) / s     # origin if all x >= 0
        self.end = max(0.0, float(prob.x[-1])) / s      # origin if all x <= 0
        self.end_fixed = prob.x[-1] <= 0
        self.atol = 1e-13 * self.Sw[-1]
        self.vscale = float(np.abs(y).max()) + 1.0
        self.layers = []

    def _seg(self, p, q, i0, i1):
        """Coefficients of the segment cost
        C(u, v) = Puu u^2 + 2 Puv u v + Pvv v^2 - 2 Ru u - 2 Rv v + YY
        for the line from (p, u) to (q, v) over data indices [i0, i1)."""
        with np.errstate(divide="ignore", invalid="ignore"):
            L = q - p
            W0 = self.Sw[i1] - self.Sw[i0]
            X1 = self.Sx[i1] - self.Sx[i0]
            X2 = self.Sxx[i1] - self.Sxx[i0]
            Y0 = self.Sy[i1] - self.Sy[i0]
            XY = self.Sxy[i1] - self.Sxy[i0]
            YY = self.Syy[i1] - self.Syy[i0]
            W1 = (X1 - p * W0) / L
            W2 = (X2 - 2.0 * p * X1 + p * p * W0) / (L * L)
            Y1 = (XY - p * Y0) / L
        return W0 - 2.0 * W1 + W2, W1 - W2, W2, Y0 - Y1, Y1, YY

    def _step(self, a, b, c, p, q, i0, i1, start_fixed=False):
        """Add a segment from knot p (value u, cost a u^2 + b u + c) to knot q
        and minimise over u; returns the new quadratic in v = f(q)."""
        Puu, Puv, Pvv, Ru, Rv, YY = self._seg(p, q, i0, i1)
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            A2 = a + Puu
            beta = b - 2.0 * Ru
            au = Pvv - Puv ** 2 / A2
            bu = -2.0 * Rv - Puv * beta / A2
            cu = YY + c - beta ** 2 / (4.0 * A2)
            # segment containing the origin: u = (p / q) v
            con = start_fixed | ((p < 0) & (q > 0))
            rho = np.where(start_fixed, 0.0, p / q)
            ac = A2 * rho ** 2 + 2.0 * Puv * rho + Pvv
            bc = beta * rho - 2.0 * Rv
            cc = c + YY
            na = np.maximum(np.where(con, ac, au), 0.0)
            nb = np.where(con, bc, bu)
            nc = np.where(con, cc, cu)
        ok = ((q > p) & (con | (A2 > self.atol)) & np.isfinite(na)
              & np.isfinite(nb) & np.isfinite(nc))
        return na, nb, nc, ok

    def _first_layer(self):
        J = np.nonzero(self.cnt >= self.prob.m)[0]
        z = np.zeros(J.size)
        start_fixed = self.prob.x[0] >= 0
        a, b, c, ok = self._step(z, z, z, np.full(J.size, self.start), self.cs[J],
                                 np.zeros(J.size, int), self.cnt[J],
                                 start_fixed=np.full(J.size, start_fixed))
        J, a, b, c = J[ok], a[ok], b[ok], c[ok]
        return {"owner": J, "a": a, "b": b, "c": c, "parent": np.full(J.size, -1)}

    def _next_layer(self, L, bound=None):
        m = self.prob.m
        own, out = L["owner"], {"owner": [], "a": [], "b": [], "c": [], "parent": []}
        for j in range(self.cs.size):
            imax = np.searchsorted(self.cnt, self.cnt[j] - m, side="right") - 1
            if imax < 0:
                continue
            e = np.searchsorted(own, imax, side="right")
            if e == 0:
                continue
            o = own[:e]
            a, b, c, ok = self._step(L["a"][:e], L["b"][:e], L["c"][:e], self.cs[o],
                                     np.full(e, self.cs[j]), self.cnt[o],
                                     np.full(e, self.cnt[j]),
                                     start_fixed=np.zeros(e, bool))
            idx = np.nonzero(ok)[0]
            if idx.size == 0:
                continue
            keep = idx[_lower_envelope(a[idx], b[idx], c[idx], self.vscale, bound)]
            if keep.size == 0:
                continue
            out["owner"].append(np.full(keep.size, j))
            out["a"].append(a[keep])
            out["b"].append(b[keep])
            out["c"].append(c[keep])
            out["parent"].append(keep)
        if not out["owner"]:
            return None
        return {k: np.concatenate(v) for k, v in out.items()}

    def best(self, n, bound=None):
        """Best breakpoints (unscaled) for n segments, or None. `bound` is an
        upper bound on the optimal RSS for n and more segments (e.g. the RSS
        of the fit with n - 1 segments); it enables exact pruning."""
        k = n - 1
        if k < 1:
            return None
        while len(self.layers) < k:
            L = self._first_layer() if not self.layers else self._next_layer(self.layers[-1], bound)
            if L is None or L["owner"].size == 0:
                return None
            self.layers.append(L)
        L = self.layers[k - 1]
        N, m = self.prob.N, self.prob.m
        sel = np.nonzero(N - self.cnt[L["owner"]] >= m)[0]
        if sel.size == 0:
            return None
        o = L["owner"][sel]
        a, b, c = L["a"][sel], L["b"][sel], L["c"][sel]
        p = self.cs[o]
        i0, i1 = self.cnt[o], np.full(sel.size, N)
        with np.errstate(divide="ignore", invalid="ignore"):
            if self.end_fixed:                     # f(end) = f(0) = 0
                Puu, Puv, Pvv, Ru, Rv, YY = self._seg(p, np.zeros_like(p), i0, i1)
                A2 = a + Puu
                beta = b - 2.0 * Ru
                cost = np.where(A2 > self.atol, c + YY - beta ** 2 / (4.0 * A2), np.inf)
            else:
                na, nb, nc, ok = self._step(a, b, c, p, np.full(sel.size, self.end), i0, i1,
                                            start_fixed=np.zeros(sel.size, bool))
                cost = np.where(ok & (na > self.atol), nc - nb ** 2 / (4.0 * na), np.inf)
        if not np.any(np.isfinite(cost)):
            return None
        g = int(sel[np.argmin(cost)])
        knots = []
        for lev in range(k - 1, -1, -1):
            knots.append(self.layers[lev]["owner"][g])
            g = self.layers[lev]["parent"][g]
        return self.c[np.array(knots[::-1])]


def _fit_n(prob, n, t_prev, rng, n_random, n_insert, n_deep=2, dp=None):
    """Best n-segment fit. Returns (breakpoints, rss) or None if infeasible."""
    k = n - 1
    if k == 0:
        return np.empty(0), prob.solve(np.empty(0))[1]
    starts = []
    if dp is not None:
        bound = None
        if t_prev is not None:
            bound = prob.solve(t_prev)[1] * (1 + 1e-9) + 1e-300
        t_dp = dp.best(n, bound)
        if t_dp is not None and prob.feasible(t_dp):
            starts.append(t_dp)
    if t_prev is not None and t_prev.size == k - 1:
        starts += prob.insertion_starts(t_prev, n_insert)
    eq = prob.equal_start(k)
    if eq is not None:
        starts.append(eq)
    for _ in range(n_random):
        s = prob.random_start(k, rng)
        if s is not None:
            starts.append(s)
    if not starts:
        return None
    # cheap refinement of every start, then the expensive moves on the
    # few best distinct local minima
    local = []
    for s in starts:
        t, v = prob.descend(s)
        local.append((v, t))
    local.sort(key=lambda z: z[0])
    distinct = []
    for v, t in local:
        if all(np.max(np.abs(t - u)) > 1e-9 * prob.scale for _, u in distinct):
            distinct.append((v, t))
        if len(distinct) == n_deep:
            break
    best_t, best_v = None, np.inf
    for v, t in distinct:
        t, v = prob.deep_refine(t, v)
        if v < best_v:
            best_t, best_v = t, v
    return best_t, best_v


# --------------------------------------------------------------------------
# Summaries
# --------------------------------------------------------------------------

def _summarize(prob, t, count_breakpoints, absolute_sigma):
    t = np.asarray(t, dtype=float)
    n = t.size + 1
    N = prob.N
    x, sw = prob.x, prob.sw
    beta, rss = prob.solve(t)
    p_true = 2 * n - 1
    p_test = p_true if count_breakpoints else n

    # slopes of each segment
    L = np.tril(np.ones((n, n)))
    slopes = L @ beta

    # vertices: the points bounding the segments, from the origin (or the
    # lowest x) to the highest x (or the origin)
    lo, hi = min(0.0, float(x[0])), max(0.0, float(x[-1]))
    xv = np.concatenate(([lo], t, [hi]))
    yv = evaluate(xv, t, beta)
    intercepts = yv[:-1] - slopes * xv[:-1]

    # Gauss-Newton covariance of [b0, c_1..c_{n-1}, t_1..t_{n-1}]
    A = design_matrix(x, t)
    D = np.empty((N, t.size))
    for k in range(t.size):
        # d/dt of the hinge; a data point exactly at the breakpoint gets the
        # average of the one-sided derivatives (H(0) = 1/2)
        at = np.abs(x - t[k]) <= 1e-9 * prob.scale
        H = np.where(at, 0.5, (x > t[k]).astype(float))
        D[:, k] = beta[k + 1] * (float(t[k] < 0) - H)
    J = np.column_stack([A, D]) * sw[:, None]
    dof_true = N - p_true
    if absolute_sigma:
        s2 = 1.0
    elif dof_true > 0:
        s2 = rss / dof_true
    else:
        s2 = np.nan
    cov = np.linalg.pinv(J.T @ J) * s2
    cov_b = cov[:n, :n]
    slope_se = np.sqrt(np.clip(np.diag(L @ cov_b @ L.T), 0, None))
    t_se = np.sqrt(np.clip(np.diag(cov[n:, n:]), 0, None)) if t.size else np.empty(0)

    # intercept of segment j: a_j = -sum_{k<j} c_k t_k - sum_k c_k (-t_k)_+
    c = beta[1:]
    G = np.zeros((n, cov.shape[0]))
    for j in range(n):
        for k in range(t.size):
            before = 1.0 if k < j else 0.0
            G[j, 1 + k] = -t[k] * before - max(-t[k], 0.0)
            G[j, n + k] = -c[k] * before + c[k] * float(t[k] < 0)
    intercept_se = np.sqrt(np.clip(np.diag(G @ cov @ G.T), 0, None))

    # data membership (segment j holds t_{j-1} < x <= t_j)
    seg_sorted = np.searchsorted(t, x, side="left")
    point_segment = np.empty(N, dtype=int)
    point_segment[prob.order] = seg_sorted + 1

    segments = []
    for j in range(n):
        ids = np.nonzero(seg_sorted == j)[0]
        first, last = ids[0], ids[-1]
        segments.append({
            "segment": j + 1,
            "x_start": float(xv[j]), "y_start": float(yv[j]),
            "x_end": float(xv[j + 1]), "y_end": float(yv[j + 1]),
            "slope": float(slopes[j]), "slope_se": float(slope_se[j]),
            "intercept": float(intercepts[j]), "intercept_se": float(intercept_se[j]),
            "n_points": int(ids.size),
            "first_data_point": {"index": int(prob.order[first]),
                                 "x": float(x[first]), "y": float(prob.y[first])},
            "last_data_point": {"index": int(prob.order[last]),
                                "x": float(x[last]), "y": float(prob.y[last])},
        })

    breakpoints = [{"x": float(t[k]), "x_se": float(t_se[k]), "y": float(yv[k + 1])}
                   for k in range(t.size)]

    return {
        "n_segments": n,
        "n_params_test": p_test,
        "n_params_total": p_true,
        "rss": rss,
        "dof_resid": N - p_test,
        "coefficients": [float(b) for b in beta],
        "breakpoints": breakpoints,
        "vertices": [(float(a), float(b)) for a, b in zip(xv, yv)],
        "segments": segments,
        "point_segment": point_segment.tolist(),
        "covariance": cov.tolist(),
    }


# --------------------------------------------------------------------------
# Public driver
# --------------------------------------------------------------------------

def select_segments(x, y, sigma=None, alpha=0.05, min_pts=2, n_max=None,
                    count_breakpoints=True, stop_early=True, n_random=4,
                    n_insert=3, grid=20000, max_cand=400, absolute_sigma=False,
                    seed=0, verbose=False):
    """
    Fit continuous piecewise-linear models through the origin for
    n = 1, 2, ... segments and choose n by sequential F-tests.

    Parameters
    ----------
    x, y : array_like          data (1-D, same length)
    sigma : array_like, opt.   1-sigma uncertainties on y (weighted fit)
    alpha : float              significance level of each F-test
    min_pts : int              minimum number of data points per segment
    n_max : int, opt.          largest n to try (default: largest testable)
    count_breakpoints : bool   count breakpoints as free parameters
                               (each added segment adds 2 parameters; if
                               False it adds 1)
    stop_early : bool          stop fitting at the first non-significant
                               step (False: keep fitting up to n_max so the
                               full table is available; selection is the
                               same)
    n_random, n_insert : int   number of random / insertion starts per n
    grid : int                 max candidate positions per breakpoint scan
    max_cand : int             max candidate breakpoint positions in the
                               exact dynamic program (all 2N data-side
                               positions are used when 2N <= max_cand)
    absolute_sigma : bool      treat sigma as absolute (do not rescale the
                               covariance by the residual variance)
    seed : int                 random seed for the random starts

    Returns
    -------
    dict with keys
        selected_n, stop_reason, table (one row per n tested),
        selected (summary of the chosen model), models (summaries for all
        fitted n), settings.
    """
    x = np.asarray(x, dtype=float).ravel()
    y = np.asarray(y, dtype=float).ravel()
    if x.size != y.size:
        raise ValueError("x and y must have the same length")
    if sigma is None:
        w = np.ones_like(x)
    else:
        sigma = np.asarray(sigma, dtype=float).ravel()
        if sigma.size != x.size or np.any(sigma <= 0):
            raise ValueError("sigma must be positive and the same length as x")
        w = 1.0 / sigma ** 2
    good = np.isfinite(x) & np.isfinite(y) & np.isfinite(w)
    if not np.all(good):
        raise ValueError("x, y and sigma must be finite")
    if min_pts < 1:
        raise ValueError("min_pts must be >= 1")
    if np.all(x == 0):
        raise ValueError("all x are zero; a line through the origin is undetermined")

    prob = _Problem(x, y, w, min_pts, grid)
    N = prob.N
    rng = np.random.default_rng(seed)
    knot_dp = _KnotDP(prob, max_cand) if max_cand and max_cand > 0 else None

    def npar(n):
        return 2 * n - 1 if count_breakpoints else n

    n_cap = 1
    while (n_cap + 1) * min_pts <= N and N - npar(n_cap + 1) >= 1:
        n_cap += 1
    n_max = n_cap if n_max is None else max(1, min(int(n_max), n_cap))

    # RSS at or below this is round-off: treat it as an exact fit
    rss_zero = 1e-20 * float(np.sum(w * y * y)) + 1e-300

    t1, rss1 = _fit_n(prob, 1, None, rng, n_random, n_insert)
    fits = {1: (t1, rss1)}
    table = [{"n": 1, "p": npar(1), "rss": rss1, "dof": N - npar(1),
              "F": None, "p_value": None, "significant": None}]
    if verbose:
        print(f"n = 1: RSS = {rss1:.6g}", file=sys.stderr)

    selected, stop_reason, decided = 1, None, False
    for n in range(2, n_max + 1):
        r = _fit_n(prob, n, fits[n - 1][0], rng, n_random, n_insert, dp=knot_dp)
        if r is None:
            if not decided:
                stop_reason = f"no admissible {n}-segment configuration (min_pts = {min_pts})"
                decided = True
            break
        t_n, rss_n = r
        fits[n] = (t_n, rss_n)
        rss_prev = fits[n - 1][1]
        dpar, dof = npar(n) - npar(n - 1), N - npar(n)
        drss = max(rss_prev - rss_n, 0.0)
        if rss_prev <= rss_zero:            # previous model already fits exactly
            F, pval = np.nan, 1.0
        elif rss_n <= rss_zero:             # this model fits exactly
            F, pval = np.inf, 0.0
        else:
            F = (drss / dpar) / (rss_n / dof)
            pval = float(stats.f.sf(F, dpar, dof))
        sig = bool(pval < alpha)
        table.append({"n": n, "p": npar(n), "rss": rss_n, "dof": dof,
                      "F": float(F), "p_value": pval, "significant": sig})
        if verbose:
            print(f"n = {n}: RSS = {rss_n:.6g}, F = {F:.4g}, p = {pval:.3g}", file=sys.stderr)
        if not decided:
            if sig:
                selected = n
            else:
                stop_reason = (f"going from {n - 1} to {n} segments is not significant "
                               f"(p = {pval:.3g} >= alpha = {alpha})")
                decided = True
        if decided and stop_early:
            break
    if not decided:
        if n_cap == 1:
            stop_reason = (f"no test is possible: {N} points with min_pts = {min_pts} "
                           f"cannot support 2 segments with residual degrees of freedom")
        elif n_max == 1:
            stop_reason = "n_max = 1, so no test was made"
        elif n_max == n_cap:
            stop_reason = f"reached the largest testable n = {n_max} with every step significant"
        else:
            stop_reason = f"reached n_max = {n_max} with every step significant"

    models = {n: _summarize(prob, fits[n][0], count_breakpoints, absolute_sigma and sigma is not None)
              for n in fits}
    return {
        "selected_n": selected,
        "stop_reason": stop_reason,
        "table": table,
        "selected": models[selected],
        "models": models,
        "settings": {"N": N, "alpha": alpha, "min_pts": min_pts, "n_max": n_max,
                     "count_breakpoints": count_breakpoints, "weighted": sigma is not None,
                     "absolute_sigma": bool(absolute_sigma and sigma is not None),
                     "x_range": [float(prob.x[0]), float(prob.x[-1])]},
    }


# --------------------------------------------------------------------------
# Reporting
# --------------------------------------------------------------------------

def _g(v, w=11, p=6):
    if v is None:
        return "-".rjust(w)
    if isinstance(v, float) and not np.isfinite(v):
        return ("inf" if v > 0 else "nan").rjust(w)
    return f"{v:{w}.{p}g}"


def print_report(res, file=sys.stdout):
    s = res["settings"]
    pr = lambda *a: print(*a, file=file)
    pr(f"N = {s['N']} points, x in [{s['x_range'][0]:.6g}, {s['x_range'][1]:.6g}]; "
       f"alpha = {s['alpha']}; min points per segment = {s['min_pts']}"
       + ("; weighted" if s["weighted"] else ""))
    pr("Parameters per model: "
       + ("2n-1 (n slopes + n-1 breakpoints)" if s["count_breakpoints"] else "n (slopes only)"))
    pr("")
    pr("Sequential F-tests (each row compares n with n-1 segments)")
    pr(f"{'n':>4}{'p':>5}{'RSS':>14}{'dof':>7}{'F':>12}{'p-value':>12}  significant")
    for r in res["table"]:
        sig = "" if r["significant"] is None else ("yes" if r["significant"] else "no")
        pr(f"{r['n']:>4}{r['p']:>5}{_g(r['rss'], 14)}{r['dof']:>7}"
           f"{_g(r['F'], 12, 5)}{_g(r['p_value'], 12, 4)}  {sig}")
    pr("")
    m = res["selected"]
    pr(f"Selected model: n = {res['selected_n']} segment(s). Stopped because {res['stop_reason']}.")
    pr(f"RSS = {m['rss']:.6g}, residual dof = {m['dof_resid']}")
    pr("")
    pr("Segments (y = slope * x + intercept on [x_start, x_end])")
    pr(f"{'seg':>4}{'x_start':>12}{'x_end':>12}{'n_pts':>7}{'slope':>13}{'slope_SE':>12}"
       f"{'intercept':>13}{'int_SE':>12}")
    for g in m["segments"]:
        pr(f"{g['segment']:>4}{_g(g['x_start'], 12)}{_g(g['x_end'], 12)}{g['n_points']:>7}"
           f"{_g(g['slope'], 13)}{_g(g['slope_se'], 12, 3)}{_g(g['intercept'], 13)}"
           f"{_g(g['intercept_se'], 12, 3)}")
    pr("")
    if m["breakpoints"]:
        pr("Breakpoints")
        pr(f"{'k':>4}{'x':>14}{'x_SE':>12}{'f(x)':>14}")
        for k, b in enumerate(m["breakpoints"], 1):
            pr(f"{k:>4}{_g(b['x'], 14)}{_g(b['x_se'], 12, 3)}{_g(b['y'], 14)}")
        pr("")
    pr("Vertices of the fit (points bounding the segments)")
    pr(f"{'':>4}{'x':>14}{'y':>14}")
    for i, (a, b) in enumerate(m["vertices"]):
        pr(f"{i:>4}{_g(a, 14)}{_g(b, 14)}")
    pr("")
    pr("Data points bounding each segment (row index in the input, 0-based)")
    pr(f"{'seg':>4}{'first_row':>11}{'x':>13}{'y':>13}{'last_row':>11}{'x':>13}{'y':>13}")
    for g in m["segments"]:
        a, b = g["first_data_point"], g["last_data_point"]
        pr(f"{g['segment']:>4}{a['index']:>11}{_g(a['x'], 13)}{_g(a['y'], 13)}"
           f"{b['index']:>11}{_g(b['x'], 13)}{_g(b['y'], 13)}")


def _jsonable(res, include_all_models=False):
    out = {k: v for k, v in res.items() if k != "models"}
    if include_all_models:
        out["models"] = {str(k): v for k, v in res["models"].items()}
    return out


# --------------------------------------------------------------------------
# Command line
# --------------------------------------------------------------------------

def _load(path, xcol, ycol, sigcol, delimiter):
    if delimiter is None:
        with open(path) as fh:
            for line in fh:
                s = line.strip()
                if s and not s.startswith("#"):
                    delimiter = "," if "," in s else None
                    break
    arr = np.atleast_2d(np.genfromtxt(path, delimiter=delimiter, comments="#", dtype=float))
    cols = [xcol, ycol] + ([sigcol] if sigcol is not None else [])
    sub = arr[:, cols]
    good = np.all(np.isfinite(sub), axis=1)
    if (~good).sum():
        print(f"note: skipped {(~good).sum()} non-numeric or incomplete row(s)", file=sys.stderr)
    sub = sub[good]
    return sub[:, 0], sub[:, 1], (sub[:, 2] if sigcol is not None else None)


def _demo_data(seed=1):
    rng = np.random.default_rng(seed)
    x = np.sort(rng.uniform(0.0, 10.0, 150))
    t_true, s_true = (3.0, 6.5), (1.0, 3.0, 0.8)
    y = (s_true[0] * x + (s_true[1] - s_true[0]) * np.maximum(x - t_true[0], 0)
         + (s_true[2] - s_true[1]) * np.maximum(x - t_true[1], 0))
    y += rng.normal(0.0, 0.3, x.size)
    return x, y


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Continuous piecewise-linear regression through the origin, "
                    "with the number of segments chosen by sequential F-tests.")
    ap.add_argument("file", nargs="?", help="data file (CSV or whitespace-delimited)")
    ap.add_argument("--xcol", type=int, default=0, help="column of x (0-based, default 0)")
    ap.add_argument("--ycol", type=int, default=1, help="column of y (0-based, default 1)")
    ap.add_argument("--sigma-col", type=int, default=None, help="column of y uncertainties (optional)")
    ap.add_argument("--delimiter", default=None, help="field delimiter (default: auto)")
    ap.add_argument("--alpha", type=float, default=0.05, help="F-test significance level (default 0.05)")
    ap.add_argument("--min-pts", type=int, default=2, help="minimum data points per segment (default 2)")
    ap.add_argument("--n-max", type=int, default=None, help="largest number of segments to try")
    ap.add_argument("--slopes-only", action="store_true",
                    help="count only slopes as parameters (1 per added segment instead of 2)")
    ap.add_argument("--full-scan", action="store_true",
                    help="keep fitting up to n-max after the first non-significant step")
    ap.add_argument("--starts", type=int, default=4, help="random starts per n (default 4)")
    ap.add_argument("--grid", type=int, default=20000,
                    help="max candidate positions per breakpoint scan (default 20000)")
    ap.add_argument("--max-cand", type=int, default=400,
                    help="candidate breakpoints in the exact DP (default 400; 0 disables)")
    ap.add_argument("--absolute-sigma", action="store_true", help="treat sigmas as absolute")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--json", default=None, help="write results to this JSON file")
    ap.add_argument("--json-all", action="store_true", help="include every fitted n in the JSON")
    ap.add_argument("--demo", action="store_true", help="run on synthetic data (breaks at 3 and 6.5)")
    ap.add_argument("-v", "--verbose", action="store_true")
    a = ap.parse_args(argv)

    if a.demo:
        x, y = _demo_data()
        sigma = None
        print("Demo: 150 points, true breakpoints x = 3.0, 6.5; true slopes 1.0, 3.0, 0.8; noise sd 0.3\n")
    elif a.file:
        x, y, sigma = _load(a.file, a.xcol, a.ycol, a.sigma_col, a.delimiter)
    else:
        ap.error("give a data file or --demo")

    res = select_segments(x, y, sigma=sigma, alpha=a.alpha, min_pts=a.min_pts, n_max=a.n_max,
                          count_breakpoints=not a.slopes_only, stop_early=not a.full_scan,
                          n_random=a.starts, grid=a.grid, max_cand=a.max_cand,
                          absolute_sigma=a.absolute_sigma,
                          seed=a.seed, verbose=a.verbose)
    print_report(res)
    if a.json:
        with open(a.json, "w") as fh:
            json.dump(_jsonable(res, a.json_all), fh, indent=2)
        print(f"\nwrote {a.json}")
    return res


if __name__ == "__main__":
    try:
        main()
    except BrokenPipeError:          # e.g. output piped into `head`
        sys.stderr.close()
