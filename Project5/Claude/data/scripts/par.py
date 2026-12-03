"""Tiny fork-based parallel map over energy chunks (numpy BLAS threads off)."""
import multiprocessing as mp
import numpy as np

_STATE = {}


def _call(args):
    key, i0, i1 = args
    f, arr = _STATE[key]
    return f(arr[i0:i1])


def pmap(f, E, nproc=24, chunk=2000):
    """Evaluate f(E[i0:i1]) -> array (..., n) in parallel and concatenate on the last axis."""
    E = np.asarray(E)
    n = len(E)
    if n == 0:
        return f(E)
    if nproc <= 1 or n <= chunk:
        return f(E)
    key = id(f)
    _STATE[key] = (f, E)
    tasks = [(key, i, min(i + chunk, n)) for i in range(0, n, chunk)]
    ctx = mp.get_context('fork')
    try:
        with ctx.Pool(nproc) as pool:
            res = pool.map(_call, tasks, chunksize=1)
    finally:
        del _STATE[key]
    return np.concatenate(res, axis=-1)
