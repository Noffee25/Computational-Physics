"""One-off repair of the tables written by the first make_xs.py production run.

That run Doppler-broadened all the way to the top of the table, so within ~6 Doppler
widths of the last energy only half of the Gaussian kernel was integrated (H-1 elastic
at 20 MeV came out 0.241 b instead of 0.482 b), and some tables ran to 21 MeV.
Transport never sees these energies (fission neutrons are capped at 9.999 MeV by the
class ENERGY routine and nothing up-scatters), but the tables should be right.
make_xs.py is now fixed (broadening below ECUT = 1 MeV only, tables end at 20 MeV);
this script applies the same rule to the existing files without re-broadening:

  for E >= 1 MeV:  elastic, fission <- 0 K values (cached 0 K reconstruction)
                   capture         <- 0 K capture + absorption-type channels
  other column unchanged; total recomputed; rows above 20 MeV dropped and an exact
  20 MeV row added by interpolation if needed.  Files are replaced atomically.

usage: python -I patch_topend.py <ENDF dir> <data/xs dir> <0 K cache dir> [nuclide ...]
"""
import os
import sys
import pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np

from reconstruct import Nuclide
from make_xs import FILES, ZR_ISOTOPES, split_other, ECUT, EMAX_OUT


def zeroK(nuc, cache, E):
    """0 K (el, cap + absorption-type, fis) on energies E (eV)."""
    d = np.load(cache / f'{nuc.name}_0K.npz')
    el = np.interp(E, d['E'], d['el'])
    cap = np.interp(E, d['E'], d['cap'])
    fis = np.interp(E, d['E'], d['fis'])
    _, absn = split_other(nuc, E)
    return el, cap + absn, fis


def patch(path, partials):
    lines = path.read_text().splitlines()
    head = [l for l in lines if l.startswith('#')]
    A = np.array([[float(x) for x in l.split()] for l in lines if l.strip() and not l.startswith('#')])
    E = A[:, 0] * 1e6
    hi = E >= ECUT
    el, cap, fis = partials(E[hi])
    A[hi, 2], A[hi, 3], A[hi, 4] = el, cap, fis
    # truncate at 20 MeV (exact end point)
    if E.max() > EMAX_OUT or not np.any(np.isclose(E, EMAX_OUT, rtol=1e-12, atol=0)):
        keep = E < EMAX_OUT * (1 - 1e-12)
        row = np.array([np.interp(EMAX_OUT, E, A[:, c]) for c in range(A.shape[1])])
        row[0] = EMAX_OUT * 1e-6
        A = np.vstack([A[keep], row])
    A[:, 1] = A[:, 2] + A[:, 3] + A[:, 4] + A[:, 5]
    assert np.all(np.diff(A[:, 0]) > 0) and np.all(np.isfinite(A))
    tmp = path.with_suffix('.tmp')
    with open(tmp, 'w') as f:
        for h in head:
            f.write(h + '\n')
        f.write('# patched: E >= 1 MeV copied from the 0 K reconstruction (no broadening), end point 20 MeV\n')
        for r in A:
            f.write('%.9e %.7e %.7e %.7e %.7e %.7e\n' % tuple(r))
    os.replace(tmp, path)
    return len(A), int(hi.sum())


def main():
    X, OUT, CACHE = (pathlib.Path(a) for a in sys.argv[1:4])
    which = sys.argv[4:] or list(FILES) + ['Zr']
    for name, fname in FILES.items():
        if name not in which:
            continue
        files = sorted(OUT.glob(f'xs_{name}_*K.dat'))
        if not files:
            continue
        nuc = Nuclide(str(X / fname), name)
        for f in files:
            n, nh = patch(f, lambda E: zeroK(nuc, CACHE, E))
            print(f'{f.name}: {n} rows, {nh} rows >= 1 MeV replaced by 0 K values', flush=True)
    f = OUT / 'xs_Zr_293.6K.dat'
    if 'Zr' in which and f.exists():
        isos = [(Nuclide(str(X / fn), iso), ab) for fn, iso, ab in ZR_ISOTOPES]
        tot_ab = sum(ab for _, ab in isos)

        def zr(E):
            acc = [np.zeros_like(E) for _ in range(3)]
            for nuc, ab in isos:
                for r, y in enumerate(zeroK(nuc, CACHE, E)):
                    acc[r] += (ab / tot_ab) * y
            return acc
        n, nh = patch(f, zr)
        print(f'{f.name}: {n} rows, {nh} rows >= 1 MeV replaced by 0 K values', flush=True)


if __name__ == '__main__':
    main()
