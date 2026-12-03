"""Validation of the processed tables in data/xs (pure numpy; reads only our own output).

Checks
  * grid sanity: strictly ascending energies, finite and non-negative partials,
    total = sum of partials, coverage 1e-11 .. 20 MeV;
  * 2200 m/s values (0.0253 eV) against ENDF/B-VIII.0 (Brown et al. 2018, Table XLIII)
    and the Atlas / standards values collected in research/moderator_constants.json;
  * infinitely dilute capture / fission resonance integrals, 0.5 eV .. 20 MeV;
  * the 6.67-eV U-238 capture resonance: peak height and area at each temperature
    (Doppler broadening lowers and widens the peak but conserves its area);
  * comparison of U-235 fission with the course table u235fission.in.
Writes data/validation/xs_checks.json and data/validation/xs_validation.{png,pdf}.
usage: python -I validate_xs.py <data/xs dir> <u235fission.in> <out dir>
"""
import sys, json, pathlib
import numpy as np

REF = {   # 0 K / 2200 m/s reference values (b)
    'U235': dict(fission=586.7, capture=99.38, src='ENDF/B-VIII.0 (Brown 2018, Table XLIII)'),
    'U238': dict(capture=2.684, src='ENDF/B-VIII.0 (Brown 2018, Table XLIII)'),
    'H1': dict(capture=0.3326, elastic_free=20.491, src='Sears 1992; Atlas 2018 (free atom)'),
    'O16': dict(capture=0.00017, elastic_free=3.761, src='Atlas 2018; ENDF/B-VIII.1 0.17 mb'),
    'Zr': dict(capture=0.185, src='Sears 1992 (natural Zr)'),
}
RI_REF = {'U238_capture': (275.3, 'ENDF/B-VIII.1 275.3 b; Atlas 277 +/- 3 b (Pritychenko 2025)'),
          'U235_fission': (275.0, 'Atlas 275 +/- 5 b (approximate)'),
          'U235_capture': (140.0, 'Atlas about 140 b (approximate)')}


def load(path):
    A = np.loadtxt(path, comments='#')
    return A[:, 0] * 1e6, A[:, 1:]          # eV; total, elastic, capture, fission, other


def interp(E, Y, e):
    return float(np.interp(e, E, Y))


def res_integral(E, s, e0=0.5, e1=2.0e7):
    """Integral of s dE/E for lin-lin data, exact per interval."""
    m = (E >= e0) & (E <= e1)
    x, y = E[m], s[m]
    # integral of (a + b E)/E over [x0, x1] = a ln(x1/x0) + b (x1 - x0)
    b = np.diff(y) / np.diff(x)
    a = y[:-1] - b * x[:-1]
    return float(np.sum(a * np.log(x[1:] / x[:-1]) + b * np.diff(x)))


def main():
    XS, U235F, OUT = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]), pathlib.Path(sys.argv[3])
    OUT.mkdir(parents=True, exist_ok=True)
    res = {'files': {}, 'thermal': {}, 'resonance_integrals': {}, 'u238_6p67eV': {}, 'u235_vs_course': {}}
    for f in sorted(XS.glob('xs_*K.dat')):
        E, Y = load(f)
        tot, el, cap, fis, oth = Y.T
        chk = dict(N=int(len(E)), Emin=float(E[0]), Emax=float(E[-1]),
                   ascending=bool(np.all(np.diff(E) > 0)), finite=bool(np.all(np.isfinite(Y))),
                   nonneg=bool(np.all(Y[:, 1:] >= 0)),
                   sum_rule_max_rel=float(np.max(np.abs(tot - (el + cap + fis + oth)) / np.maximum(tot, 1e-30))))
        res['files'][f.name] = chk
        name, T = f.stem.split('_')[1], f.stem.split('_')[2]
        th = dict(elastic=interp(E, el, 0.0253), capture=interp(E, cap, 0.0253), fission=interp(E, fis, 0.0253))
        res['thermal'][f'{name}_{T}'] = th
        if T == '293.6K' and name in ('U235', 'U238'):
            res['resonance_integrals'][f'{name}_capture'] = res_integral(E, cap)
            if name == 'U235':
                res['resonance_integrals'][f'{name}_fission'] = res_integral(E, fis)
        if name == 'U238':
            m = (E > 6.0) & (E < 7.4)
            j = int(np.argmax(cap[m]))
            area = float(np.trapezoid(cap[(E > 4.0) & (E < 9.5)], E[(E > 4.0) & (E < 9.5)]))
            res['u238_6p67eV'][T] = dict(E_peak=float(E[m][j]), peak_b=float(cap[m][j]), area_b_eV=area)
    res['reference_0K'] = REF
    res['reference_RI'] = {k: v for k, v in RI_REF.items()}
    # course table u235fission.in (E in MeV?, sigma_f in b): compare on its own grid
    try:
        C = np.loadtxt(U235F)
        Ec = C[:, 0]
        Ec_eV = Ec * 1e6 if Ec.max() < 100 else Ec
        E, Y = load(XS / 'xs_U235_293.6K.dat')
        ours = np.interp(Ec_eV, E, Y[:, 3])
        for lo, hi, lab in [(1e-3, 0.5, 'thermal 1 meV-0.5 eV'), (0.5, 1e3, 'resonance 0.5 eV-1 keV'),
                            (1e3, 1e5, '1-100 keV'), (1e5, 2e7, 'fast 0.1-20 MeV')]:
            m = (Ec_eV >= lo) & (Ec_eV < hi)
            if m.sum() > 2:
                r = np.log(np.maximum(ours[m], 1e-30) / np.maximum(C[m, 1], 1e-30))
                res['u235_vs_course'][lab] = dict(n=int(m.sum()), mean_log_ratio=float(np.mean(r)),
                                                  rms_log_ratio=float(np.sqrt(np.mean(r ** 2))))
    except Exception as exc:
        res['u235_vs_course']['error'] = str(exc)
    (OUT / 'xs_checks.json').write_text(json.dumps(res, indent=1))

    # ------------------------------------------------------------------ figure
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / 'figures'))
        import style
        style.setup()
        fig, axs = plt.subplots(1, 2, figsize=(style.COL2, 2.5), gridspec_kw=dict(wspace=0.28))
        ax = axs[0]
        for nuc, col, lab, k in [('U238', style.BLUE, r'$^{238}$U capture', 2), ('U235', style.RED, r'$^{235}$U fission', 3),
                                 ('H1', style.GREEN, r'H elastic', 1), ('O16', style.AMBER, 'O elastic', 1)]:
            f = XS / f'xs_{nuc}_293.6K.dat'
            if f.exists():
                E, Y = load(f)
                ax.loglog(E, np.maximum(Y[:, k], 1e-6), color=col, lw=0.6 if 'U' in nuc else 1.2, label=lab)
        ax.set_xlim(1e-3, 2e7); ax.set_ylim(1e-3, 3e4)
        ax.set_xlabel('neutron energy (eV)'); ax.set_ylabel('cross section (b)')
        ax.legend(loc='lower left', fontsize=6.5)
        style.panel_label(ax, '(a)')
        ax = axs[1]
        for T, col, ls in [('293.6K', style.BLUE, '-'), ('600K', style.GREEN, '--'), ('900K', style.AMBER, '-.'),
                           ('1200K', style.RED, ':')]:
            f = XS / f'xs_U238_{T}.dat'
            if f.exists():
                E, Y = load(f)
                m = (E > 6.2) & (E < 7.2)
                ax.plot(E[m], Y[m, 2], color=col, ls=ls, lw=1.2 if col != style.AMBER else 1.6,
                        label=T.replace('K', ' K'))
        ax.set_yscale('log'); ax.set_xlim(6.3, 7.1)
        ax.set_xlabel('neutron energy (eV)'); ax.set_ylabel(r'$^{238}$U capture (b)')
        ax.legend(loc='upper right', fontsize=6.5)
        style.panel_label(ax, '(b)')
        style.save(fig, OUT / 'xs_validation')
    except Exception as exc:
        print('figure skipped:', exc)
    print(json.dumps({k: res[k] for k in ('thermal', 'resonance_integrals', 'u238_6p67eV', 'u235_vs_course')}, indent=1))
    bad = [k for k, v in res['files'].items() if not (v['ascending'] and v['finite'] and v['nonneg'])]
    print('grid problems:', bad or 'none')


if __name__ == '__main__':
    main()
