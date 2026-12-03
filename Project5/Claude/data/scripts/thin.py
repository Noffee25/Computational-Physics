"""Greedy thinning of lin-lin tables.

Keeps a subset of points such that linear interpolation between consecutive kept
points reproduces every dropped dense point, for every column r, within
    |y_lin - y| <= rtol*|y| + atol_frac*|total| + abs_floor .
Forced points (discontinuities, thresholds, range boundaries) are always kept.
"""
import numpy as np


def thin(E, Y, rtol, atol_frac=1e-7, abs_floor=1e-12, forced=None):
    E = np.asarray(E, float)
    Y = np.asarray(Y, float)
    N = len(E)
    if N <= 2:
        return np.arange(N)
    tot = np.abs(Y).sum(axis=0)
    tolv = rtol * np.abs(Y) + (atol_frac * tot + abs_floor)[None, :]
    if forced is None:
        forced = np.zeros(N, bool)
    forced = forced.copy()
    forced[0] = forced[-1] = True
    fidx = np.nonzero(forced)[0]
    keep = [0]
    a = 0
    fi = 1

    def ok(a, b):
        if b <= a + 1:
            return True
        Ea, Eb = E[a], E[b]
        t = (E[a + 1:b] - Ea) / (Eb - Ea)
        Ya = Y[:, a:a + 1]
        Yl = Ya + t[None, :] * (Y[:, b:b + 1] - Ya)
        return bool(np.all(np.abs(Yl - Y[:, a + 1:b]) <= tolv[:, a + 1:b]))

    while a < N - 1:
        while fidx[fi] <= a:
            fi += 1
        bmax = fidx[fi]
        lo = a + 1
        step = 2
        hi = None
        while True:
            b = a + step
            if b >= bmax:
                if ok(a, bmax):
                    lo = bmax
                    hi = None
                else:
                    hi = bmax
                break
            if ok(a, b):
                lo = b
                step *= 2
            else:
                hi = b
                break
        if hi is not None:
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if ok(a, mid):
                    lo = mid
                else:
                    hi = mid
        keep.append(lo)
        a = lo
    return np.array(keep)


def forced_mask(E, extra_energies=(), rel=2e-9):
    """Mark discontinuity pairs (spacing < rel relative) and listed energies."""
    E = np.asarray(E, float)
    f = np.zeros(len(E), bool)
    d = np.diff(E) <= rel * E[:-1]
    f[:-1] |= d
    f[1:] |= d
    for e in extra_energies:
        i = np.searchsorted(E, e)
        for j in (i - 1, i):
            if 0 <= j < len(E) and abs(E[j] - e) <= 1e-12 * e:
                f[j] = True
    f[0] = f[-1] = True
    return f
