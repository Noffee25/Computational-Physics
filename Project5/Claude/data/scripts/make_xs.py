"""Production driver: ENDF/B-VIII.0 -> pointwise tables read by lattice.f90.

usage:  python -I make_xs.py <extracted ENDF dir> <out dir (data/xs)> <cache dir> [nuclide ...]
        nuclides: H1 O16 Zr U238 U235   (default: all)

For every nuclide
  1. 0 K reconstruction (reconstruct.py): MF3 linearised; resolved resonances
     (Reich-Moore / MLBW, resonance.py) added to the MF3 backgrounds on an
     adaptive grid (lin-lin reproduces el/cap/fis to 2e-4 relative);
     unresolved range from the infinitely dilute MF3 averages (LSSF = 1).
  2. output grid = 0 K grid thinned to 3e-4;
  3. exact free-gas (SIGMA1) Doppler broadening (broaden.py) of el, cap, fis
     to each temperature below ECUT = 1 MeV (above it the Doppler width is
     < 0.1 keV and the 0 K values are copied; this also avoids the half-kernel
     artefact within ~6 Doppler widths of the top of the table); 'other'
     (threshold reactions) is not broadened;
  4. tables end at exactly 20 MeV; final thinning to 1e-3 relative (plus 1e-7
     of the total) and output.

Files written (energies in MeV, cross sections in barns):
  xs_<NUC>_<T>K.dat     E  total  elastic  capture  fission  other
                        capture includes the charged-particle (absorption-type)
                        channels (MT 5, 103-117, 600-849); 'other' = inelastic
                        (MT 4 = sum of MT 51-91) + (n,xn) (MT 16, 17, 37, ...)
  nubar_<NUC>.dat       E  nubar_total (MF1/MT452)
  inel_<NUC>.dat        'NLEV n', 'Q q1..qn' (MeV), rows: E s_51 .. s_(50+n) s_cont
                        with s_cont = MT91 + (n,xn) (treated as one evaporated neutron)
  inel_<NUC>_mt91.dat   E  theta   (evaporation temperature = <E'_cm>/2 of MF6/MT91)
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import sys
import time
import json
import pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np

from reconstruct import Nuclide
from broaden import Broadener
from par import pmap
from thin import thin, forced_mask

NPROC = int(os.environ.get('NPROC', '24'))
TEMPS_U = [293.6, 600.0, 900.0, 1200.0]
TEMPS_LIGHT = [293.6]
ECUT = 1.0e6          # eV: broaden below, copy 0 K values above
EMAX_OUT = 2.0e7      # eV: last tabulated energy
ZR_ISOTOPES = [('n-040_Zr_090.endf', 'Zr90', 0.5145), ('n-040_Zr_091.endf', 'Zr91', 0.1122),
               ('n-040_Zr_092.endf', 'Zr92', 0.1715), ('n-040_Zr_094.endf', 'Zr94', 0.1738),
               ('n-040_Zr_096.endf', 'Zr96', 0.0280)]
FILES = {'H1': 'n-001_H_001.endf', 'O16': 'n-008_O_016.endf',
         'U238': 'n-092_U_238.endf', 'U235': 'n-092_U_235.endf'}


def log(*a):
    print(time.strftime('%H:%M:%S'), *a, flush=True)


def tag(T):
    return f'{T:.1f}' if abs(T - 293.6) < 1e-6 else f'{T:.0f}'


def split_other(nuc, E):
    """(other_scatter, absorption_like) on grid E."""
    scat_mts = sorted(set(nuc.inel_mts) | set(nuc.nout_mts))
    o = nuc.other_val(E, which=scat_mts) if scat_mts else np.zeros_like(E)
    a = nuc.other_val(E, which=nuc.abs_mts) if nuc.abs_mts else np.zeros_like(E)
    return o, a


def dense_0K(nuc, cache):
    f = cache / f'{nuc.name}_0K.npz'
    if f.exists():
        d = dict(np.load(f))
        log(f'{nuc.name}: cached 0 K grid, N = {len(d["E"])}')
        return d
    t = time.time()
    nuc.nproc = NPROC
    rec = nuc.reconstruct(rtol=2e-4, log=lambda s: log(s))
    log(f'{nuc.name}: 0 K reconstruction N = {len(rec["E"])} in {time.time() - t:.0f} s')
    np.savez(f, **rec)
    return rec


def broadened_tables(nuc, rec, temps):
    """Yield (T, E, el, cap, fis, other, absn) on a thinned grid for each T."""
    E0 = rec['E']
    S0 = np.vstack([rec['el'], rec['cap'], rec['fis']])
    oth0, abs0 = split_other(nuc, E0)
    Y0 = np.vstack([S0, oth0 + abs0])
    forced = forced_mask(E0, nuc.thresholds())
    t = time.time()
    keep = thin(E0, Y0, 3e-4, atol_frac=1e-7, forced=forced)
    Eg = E0[keep]
    Eg = Eg[Eg < EMAX_OUT]
    Eg = np.append(Eg, EMAX_OUT)
    log(f'{nuc.name}: output grid {len(Eg)} points (thin 3e-4, {time.time() - t:.0f} s)')
    for T in temps:
        t = time.time()
        B = Broadener(E0, S0, nuc.AWR, T, max_pairs=400000)
        lo = Eg < ECUT
        S = np.vstack([np.interp(Eg, E0, S0[r]) for r in range(S0.shape[0])])
        S[:, lo] = pmap(B, Eg[lo], nproc=NPROC, chunk=8000) if lo.sum() > 8000 else B(Eg[lo])
        S = np.maximum(S, 0.0)
        oth, absn = split_other(nuc, Eg)
        Y = np.vstack([S, oth + absn])
        k = thin(Eg, Y, 1e-3, atol_frac=1e-7, forced=forced_mask(Eg, nuc.thresholds()))
        log(f'{nuc.name}: T = {T} K broadened in {time.time() - t:.0f} s; kept {len(k)} of {len(Eg)}')
        yield T, Eg[k], S[0][k], S[1][k], S[2][k], oth[k], absn[k]


def write_xs(path, E, el, cap, fis, oth, absn, header):
    capt = cap + absn
    tot = el + capt + fis + oth
    with open(path, 'w') as f:
        f.write(f'# {header}\n')
        f.write('# E(MeV)        total(b)       elastic        capture        fission        other(inel+nxn)\n')
        last = None
        for row in zip(E * 1e-6, tot, el, capt, fis, oth):
            e = '%.9e' % row[0]
            if e == last:              # union grids can hold energies that agree to 10 digits: keep the first
                continue
            last = e
            f.write(e + ' %.7e %.7e %.7e %.7e %.7e\n' % row[1:])


def write_nubar(nuc, path):
    r = nuc.nubar(452)
    if r is None:
        return
    E, nu, desc = r
    with open(path, 'w') as f:
        f.write(f'# {nuc.name} total nubar, ENDF/B-VIII.0 MF1/MT452 ({desc})\n# E(MeV) nubar\n')
        for e, v in zip(E, nu):
            f.write('%.9e %.7f\n' % (e * 1e-6, v))


def write_inel(nuc, path, path91):
    levels = [mt for mt in range(51, 91) if mt in nuc.mf3]
    if not levels:
        return
    cont = [mt for mt in [91] + list(nuc.nout_mts) if mt in nuc.mf3]
    grid = []
    for mt in levels + cont:
        t = nuc.mf3[mt]
        nz = np.nonzero(t.y > 0)[0]
        if len(nz) == 0:
            continue
        x0 = t.x[max(nz[0] - 1, 0)]
        grid.append(t.x[t.x >= x0])
    E = np.unique(np.concatenate(grid))
    E = E[(E > 0) & (E <= 2.0e7)]
    cols = [nuc.mf3_val(mt, E) for mt in levels]
    ccont = np.zeros_like(E)
    for mt in cont:
        ccont += nuc.mf3_val(mt, E)
    Q = [nuc.mf3raw[mt]['QI'] * 1e-6 for mt in levels]
    with open(path, 'w') as f:
        f.write(f'# {nuc.name} inelastic: discrete levels MT{levels[0]}-MT{levels[-1]} + continuum '
                f'(MT{"+".join(str(m) for m in cont)}), ENDF/B-VIII.0 MF3; E in MeV, xs in b\n')
        f.write(f'NLEV {len(levels)}\n')
        f.write('Q ' + ' '.join('%.6e' % q for q in Q) + '\n')
        for i in range(len(E)):
            f.write('%.9e ' % (E[i] * 1e-6) + ' '.join('%.5e' % c[i] for c in cols) + ' %.5e\n' % ccont[i])
    try:
        Ein, Elab, Ecm, desc = nuc.mf6_mean_energy(91)
        with open(path91, 'w') as f:
            f.write(f'# {nuc.name} MT91 evaporation temperature theta = <E_cm>/2 from {desc}\n# E(MeV) theta(MeV)\n')
            for e, m in zip(Ein, Ecm):
                f.write('%.9e %.6e\n' % (e * 1e-6, 0.5 * m * 1e-6))
    except Exception as exc:          # fall back to the built-in sqrt(E/(A/8)) model
        log(f'{nuc.name}: no MT91 temperature ({exc})')


def checks(name, T, E, el, cap, fis):
    out = {}
    for e in (0.0253, 1.0, 6.674, 1000.0, 1.0e6):
        j = int(np.searchsorted(E, e))
        j = min(max(j, 1), len(E) - 1)
        w = (e - E[j - 1]) / (E[j] - E[j - 1])
        out[f'{e:g} eV'] = [float(el[j - 1] + w * (el[j] - el[j - 1])), float(cap[j - 1] + w * (cap[j] - cap[j - 1])),
                            float(fis[j - 1] + w * (fis[j] - fis[j - 1]))]
    return out


def main():
    X = pathlib.Path(sys.argv[1])
    OUT = pathlib.Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
    CACHE = pathlib.Path(sys.argv[3]); CACHE.mkdir(parents=True, exist_ok=True)
    which = sys.argv[4:] or ['H1', 'O16', 'Zr', 'U238', 'U235']
    summary_path = OUT / 'xs_summary.json'
    summary = json.loads(summary_path.read_text()) if summary_path.exists() else {}
    for name in which:
        if name == 'Zr':
            parts = []
            for fname, iso, ab in ZR_ISOTOPES:
                nuc = Nuclide(str(X / fname), iso)
                rec = dense_0K(nuc, CACHE)
                for T, E, el, cap, fis, oth, absn in broadened_tables(nuc, rec, [293.6]):
                    parts.append((ab, E, el, cap + absn, fis, oth))
            Eu = np.unique(np.concatenate([p[1] for p in parts]))
            acc = np.zeros((4, len(Eu)))
            abund = sum(p[0] for p in parts)
            for ab, E, el, cap, fis, oth in parts:
                for r, y in enumerate((el, cap, fis, oth)):
                    acc[r] += (ab / abund) * np.interp(Eu, E, y)
            k = thin(Eu, acc, 1e-3, atol_frac=1e-7, forced=forced_mask(Eu))
            write_xs(OUT / 'xs_Zr_293.6K.dat', Eu[k], acc[0][k], acc[1][k], acc[2][k], acc[3][k], 0 * Eu[k],
                     'natural Zr (90/91/92/94/96 = 51.45/11.22/17.15/17.38/2.80 at.%), ENDF/B-VIII.0, 293.6 K free-gas')
            summary['Zr_293.6'] = dict(N=int(len(k)), checks=checks('Zr', 293.6, Eu[k], acc[0][k], acc[1][k], acc[2][k]))
            log('Zr written')
            summary_path.write_text(json.dumps(summary, indent=1))
            continue
        nuc = Nuclide(str(X / FILES[name]), name)
        rec = dense_0K(nuc, CACHE)
        temps = TEMPS_U if name.startswith('U') else TEMPS_LIGHT
        for T, E, el, cap, fis, oth, absn in broadened_tables(nuc, rec, temps):
            fn = OUT / f'xs_{name}_{tag(T)}K.dat'
            write_xs(fn, E, el, cap, fis, oth, absn,
                     f'{name} ENDF/B-VIII.0 (MAT {nuc.MAT}), 0 K reconstruction + free-gas Doppler broadening to {T} K')
            summary[f'{name}_{tag(T)}'] = dict(N=int(len(E)), checks=checks(name, T, E, el, cap + absn, fis))
            summary_path.write_text(json.dumps(summary, indent=1))
            log(f'wrote {fn.name} ({len(E)} points)')
        write_nubar(nuc, OUT / f'nubar_{name}.dat')
        write_inel(nuc, OUT / f'inel_{name}.dat', OUT / f'inel_{name}_mt91.dat')
    log('done')


if __name__ == '__main__':
    main()
