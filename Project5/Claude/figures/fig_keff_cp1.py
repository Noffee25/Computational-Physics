"""Model B, CP-1 lattice: k_inf versus pitch (oxide / metal lumps, class vs.
corrected ELOSS, heterogeneous vs homogenized) and the four-factor breakdown.
Writes figures/keff_cp1.{pdf,png} and runs/keff/cp1_optima.json.
"""
import sys, json, pathlib, re
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import style
from style import BLUE, RED, GREEN, AMBER, MAGENTA, GREY, INK
import matplotlib.pyplot as plt

ROOT = pathlib.Path(__file__).resolve().parent.parent
RUN = ROOT / 'runs' / 'keff'
FIG = ROOT / 'figures'
P_CP1 = 8.25 * 2.54

def read_summary(path):
    out = {}
    for l in open(path):
        if '=' not in l or l.startswith('#'):
            continue
        k, v = l.split('=', 1)
        v = v.split()
        try:
            out[k.strip()] = [float(x) for x in v] if len(v) > 1 else float(v[0])
        except ValueError:
            out[k.strip()] = ' '.join(v)
    return out

def load(study):
    rows = []
    for f in sorted(RUN.glob(f'{study}_p*_summary.txt')):
        s = read_summary(f)
        rows.append(s)
    rows.sort(key=lambda s: s['pitch'])
    if not rows:
        return None
    keys = ['kinf', 'eta', 'f', 'p', 'eps', 'cap238', 'cap238_res', 'fis235', 'fis238', 'abs_mod',
            'tau_th', 'L2_th', 'M2_tot']
    d = {'pitch': np.array([r['pitch'] for r in rows])}
    for k in keys:
        d[k] = np.array([r[k][0] for r in rows]); d['e' + k] = np.array([r[k][1] for r in rows])
    return d

def _fit_window(x, y, e, lo, hi, deg):
    """Weighted polynomial fit on points lo..hi-1; returns the maximum of the fitted curve."""
    xs, ys, es = x[lo:hi], y[lo:hi], np.maximum(e[lo:hi], 1e-9)
    c = np.polyfit(xs, ys, deg, w=1 / es)
    xx = np.linspace(xs[0], xs[-1], 4001)
    yy = np.polyval(c, xx)
    j = int(np.argmax(yy))
    chi2 = float(np.sum(((np.polyval(c, xs) - ys) / es) ** 2) / max(1, len(xs) - deg - 1))
    return float(xx[j]), float(yy[j]), chi2, 0 < j < len(xx) - 1


def peak(d, key='kinf', w=4):
    """Optimum of k(pitch). The peak is asymmetric, so a weighted cubic is fitted to the
    2w+1 points around the largest value (a quadratic when fewer than 6 points).
    Error = bootstrap (statistics, scaled by sqrt(chi2/dof) when that exceeds 1) combined
    with half the spread of the optima found with windows of w-1, w and w+1 points on each
    side (fit-model systematic).
    The optimum is NaN if the fitted maximum lies on the window edge (not bracketed)."""
    x, y, e = d['pitch'], d[key], d['e' + key]
    i = int(np.argmax(y))
    fits = []
    for ww in (w - 1, w, w + 1):
        lo, hi = max(0, i - ww), min(len(x), i + ww + 1)
        deg = 3 if hi - lo >= 6 else 2
        if hi - lo < deg + 2:
            continue
        xo, ko, chi2, inside = _fit_window(x, y, e, lo, hi, deg)
        fits.append(dict(w=ww, lo=lo, hi=hi, deg=deg, x=xo, k=ko, chi2=chi2, inside=inside))
    if not fits:
        return dict(x_opt=float('nan'), x_opt_err=None, k_max=float(y[i]), raw_argmax=float(x[i]),
                    raw_max=float(y[i]))
    c0 = next((f for f in fits if f['w'] == w), fits[-1])
    rng = np.random.default_rng(1)
    boots = []
    for _ in range(400):
        xb, _, _, ins = _fit_window(x, y + rng.normal(0, e), e, c0['lo'], c0['hi'], c0['deg'])
        if ins:
            boots.append(xb)
    stat = float(np.std(boots)) if len(boots) > 20 else float('nan')
    # PDG scale factor: a fit that does not describe the points (coarse scans) gets its
    # statistical error inflated by sqrt(chi2/dof)
    stat *= float(np.sqrt(max(1.0, c0['chi2'])))
    good = [f['x'] for f in fits if f['inside']]
    syst = float(np.ptp(good) / 2) if len(good) > 1 else 0.0
    return dict(x_opt=c0['x'] if c0['inside'] else float('nan'),
                x_opt_err=float(np.hypot(stat, syst)) if np.isfinite(stat) else None,
                x_opt_stat=stat, x_opt_syst=syst, k_max=c0['k'], raw_argmax=float(x[i]), raw_max=float(y[i]),
                fit_range=[float(x[c0['lo']]), float(x[c0['hi'] - 1])], fit_deg=c0['deg'],
                chi2_dof=c0['chi2'], windows=[(f['w'], round(f['x'], 3), round(f['chi2'], 2)) for f in fits])

K_FERMI_UO2, K_FERMI_MET = 1.039, 1.067      # exponential piles 27 and 29 (Fermi 1952, Table VI)
IMP_AGOT = 0.63                               # mb at 0.0253 eV (make_keff.py)


def sigma_c_maxwell(imp, kT=0.0253):
    """Flux-weighted (E exp(-E/kT)) average of the class carbon absorption plus a 1/v impurity, in mb."""
    from math import gamma, sqrt, pi
    cls = 4.45 * (0.02 / kT) ** 0.494 * gamma(2 - 0.494)
    return cls + imp * sqrt(pi) / 2 * sqrt(0.0253 / kT)


def calibrate():
    """Extra 1/v graphite absorption that makes the infinite UO2 lattice (best physics, 20.955 cm)
    reproduce Fermi's k = 1.039. Linear fit of k versus impurity (B_cp1_best at 0.63 mb, B_cp1_cal)."""
    pts = {'uo2': [], 'metal': []}
    for fuel in pts:
        f0 = RUN / f'B_cp1_best_{fuel}_p020.955_summary.txt'
        if f0.exists():
            s = read_summary(f0); pts[fuel].append((IMP_AGOT, s['kinf'][0], s['kinf'][1]))
        for f in sorted(RUN.glob(f'B_cp1_cal_{fuel}_imp*_summary.txt')):
            s = read_summary(f)
            imp = float(f.name.split('_imp')[1].split('_')[0])
            pts[fuel].append((imp, s['kinf'][0], s['kinf'][1]))
    if len(pts['uo2']) < 2:
        return None
    out = {}
    for fuel, P in pts.items():
        if len(P) < 2:
            continue
        x, y, e = map(np.array, zip(*sorted(P)))
        c = np.polyfit(x, y, 1, w=1 / e)
        out[fuel] = dict(imp=x.tolist(), k=y.tolist(), ek=e.tolist(), slope_per_mb=float(c[0]),
                         intercept=float(c[1]))
    u = out['uo2']
    imp_star = (K_FERMI_UO2 - u['intercept']) / u['slope_per_mb']
    res = dict(imp_star=float(imp_star), sigma_avg_star=sigma_c_maxwell(imp_star),
               sigma_avg_class=sigma_c_maxwell(0.0), sigma_avg_agot=sigma_c_maxwell(IMP_AGOT), fits=out)
    if 'metal' in out:
        m = out['metal']
        res['k_metal_star'] = float(m['intercept'] + m['slope_per_mb'] * imp_star)
    (RUN / 'cp1_cal.json').write_text(json.dumps(res, indent=2))
    return res


def main():
    style.setup()
    cal = calibrate()
    if cal:
        print('calibration:', {k: v for k, v in cal.items() if k != 'fits'})
    S = {k: load(k) for k in ['B_uo2', 'B_uo2_fix', 'B_metal', 'B_metal_fix', 'B_uo2_homog', 'B_metal_homog']}
    opt = {k: peak(v) for k, v in S.items() if v is not None and len(v['pitch']) > 5}
    for k, v in S.items():
        if v is None:
            continue
        j = int(np.argmin(abs(v['pitch'] - P_CP1)))
        if abs(v['pitch'][j] - P_CP1) < 1e-3:
            opt.setdefault(k, {})['at_cp1'] = {q: [float(v[q][j]), float(v['e' + q][j])]
                                               for q in ['kinf', 'eta', 'f', 'p', 'eps', 'M2_tot', 'tau_th', 'L2_th']}
    # where p*f alone peaks (the fall of eps with pitch moves the k_inf maximum to a tighter lattice)
    d = S.get('B_uo2')
    if d is not None and 'B_uo2' in opt:
        pf = d['p'] * d['f']
        epf = pf * np.hypot(d['ep'] / d['p'], d['ef'] / d['f'])
        o = peak(dict(pitch=d['pitch'], pf=pf, epf=epf), key='pf')
        opt['B_uo2']['pf_opt'] = o['x_opt']; opt['B_uo2']['pf_opt_err'] = o['x_opt_err']
    (RUN / 'cp1_optima.json').write_text(json.dumps(opt, indent=2))
    # sensitivity scans on a subset of pitches: AGOT-like graphite (class thermal, class ELOSS) and the
    # best estimate (AGOT-like graphite + Maxwellian thermal energies + ATAN2 kinematics)
    for tag in ['agot', 'best', 'calscan']:
        ag = {}
        for fuel in ['uo2', 'metal']:
            d = load(f'B_cp1_{tag}_{fuel}')
            if d is None or len(d['pitch']) < 5:
                continue
            o = peak(d, w=3)
            j = int(np.argmin(abs(d['pitch'] - P_CP1)))
            if abs(d['pitch'][j] - P_CP1) < 1e-3:
                o['k_cp1'] = float(d['kinf'][j]); o['ek_cp1'] = float(d['ekinf'][j])
                o['at_cp1'] = {q: [float(d[q][j]), float(d['e' + q][j])]
                               for q in ['kinf', 'eta', 'f', 'p', 'eps', 'M2_tot', 'tau_th', 'L2_th']}
            o['pitch'] = d['pitch'].tolist(); o['kinf'] = d['kinf'].tolist(); o['ekinf'] = d['ekinf'].tolist()
            ag[fuel] = o
        (RUN / f'cp1_{tag}.json').write_text(json.dumps(ag, indent=2))

    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    C = {k: load(f'B_cp1_calscan_{k}') for k in ['uo2', 'metal']}
    Copt = {k: (peak(v, w=3) if v is not None and len(v['pitch']) >= 6 else None) for k, v in C.items()}
    fig, axs = plt.subplots(1, 3, figsize=(style.COL2, 2.45),
                            gridspec_kw=dict(wspace=0.34, width_ratios=[1.0, 1.0, 1.0]))
    # (a) full range, class physics: lumped versus homogenized ---------------------------
    ax = axs[0]
    for key, col, ls, lab in [('B_uo2', RED, '-', 'UO$_2$ lumps'), ('B_metal', BLUE, '-', 'metal lumps'),
                              ('B_uo2_homog', RED, ':', 'UO$_2$, homog.'),
                              ('B_metal_homog', BLUE, ':', 'metal, homog.')]:
        d = S.get(key)
        if d is None:
            continue
        ax.errorbar(d['pitch'], d['kinf'], yerr=d['ekinf'], color=col, ls=ls, lw=1.1 if ls == '-' else 1.3,
                    marker='o' if ls == '-' else 's', ms=2.2 if ls == '-' else 2.0, mfc='white', mew=0.7,
                    capsize=0, label=lab)
    ax.axhline(1.0, color=GREY, lw=0.7)
    style.mark(ax, P_CP1, 'CP-1', ytext=0.12, dx=0.8)
    ax.set_xlabel('lattice pitch $a$ (cm)')
    ax.set_ylabel(r'$k_\infty$')
    ax.set_xlim(7, 61); ax.set_ylim(0.42, 1.13)
    # narrow legend in the empty upper-right corner, clear of the falling curves (x > 35 cm, k > 0.85)
    ax.legend(loc='upper right', fontsize=6.0, labelspacing=0.25, borderpad=0.3, handlelength=1.7,
              handletextpad=0.4, borderaxespad=0.3, frameon=True, facecolor='white', edgecolor='none',
              framealpha=1.0)      # white box masks the k = 1 line under the last entry
    style.panel_label(ax, '(a)', x=-0.24)
    # (b) the optimum: class, ATAN2 and refined physics; Fermi's measurements --------------
    ax = axs[1]
    series = [('B_uo2', RED, '-', 'o'), ('B_metal', BLUE, '-', 'o'),
              ('B_uo2_fix', RED, '--', None), ('B_metal_fix', BLUE, '--', None)]
    for key, col, ls, mk in series:
        d = S.get(key)
        if d is None:
            continue
        m = (d['pitch'] > 13.5) & (d['pitch'] < 29)
        ax.errorbar(d['pitch'][m], d['kinf'][m], yerr=d['ekinf'][m], color=col, ls=ls, lw=1.1, marker=mk,
                    ms=2.2, mfc='white', mew=0.7, capsize=0)
        o = opt.get(key)
        if o and np.isfinite(o.get('x_opt', np.nan)):
            ax.plot(o['x_opt'], o['k_max'], marker='v', color=col, ms=4.2, mec='white', mew=0.4, zorder=5)
    for k, col in [('uo2', RED), ('metal', BLUE)]:
        d = C.get(k)
        if d is None:
            continue
        m = (d['pitch'] > 13.5) & (d['pitch'] < 29)
        ax.errorbar(d['pitch'][m], d['kinf'][m], yerr=d['ekinf'][m], color=col, ls='-.', lw=1.5, marker='s',
                    ms=2.0, mfc=col, mew=0.0, capsize=0, alpha=0.85)
        o = Copt.get(k)
        if o and np.isfinite(o.get('x_opt', np.nan)):
            ax.plot(o['x_opt'], o['k_max'], marker='v', color=col, ms=4.2, mec='white', mew=0.4, zorder=5)
    ax.plot([P_CP1], [1.067], marker='*', ms=8, color=BLUE, mec=INK, mew=0.4, ls='none', zorder=6)
    ax.plot([P_CP1], [1.039], marker='*', ms=8, color=RED, mec=INK, mew=0.4, ls='none', zorder=6)
    style.mark(ax, P_CP1, None)
    ax.axhline(1.0, color=GREY, lw=0.7)
    ax.set_xlim(13.5, 29); ax.set_ylim(0.935, 1.112)
    ax.set_xlabel('lattice pitch $a$ (cm)')
    ax.set_ylabel(r'$k_\infty$')
    # short labels (the caption spells them out) and an opaque box, so that neither the CP-1 marker line
    # nor the falling refined curves (a > 24 cm) run through the legend text
    handles = [Line2D([], [], color=INK, ls='-', marker='o', ms=2.2, mfc='white', lw=1.1, label='class'),
               Line2D([], [], color=INK, ls='--', lw=1.1, label='ATAN2'),
               Line2D([], [], color=INK, ls='-.', lw=1.5, marker='s', ms=2.0, label='refined'),
               Line2D([], [], color=GREY, ls='none', marker='*', ms=7, mec=INK, mew=0.4, label='Fermi')]
    ax.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.47, 0.0), fontsize=6.0, ncol=1,
              handlelength=2.4, borderpad=0.35, labelspacing=0.25, borderaxespad=0.3, frameon=True,
              facecolor='white', edgecolor='none', framealpha=1.0)
    ax.text(16.2, 1.097, 'metal', color=BLUE, fontsize=7, ha='right')
    ax.text(25.3, 1.07, 'UO$_2$', color=RED, fontsize=7, ha='left')
    style.panel_label(ax, '(b)', x=-0.24)
    # (c) four factors of the UO2 lattice (class physics) ----------------------------------
    ax = axs[2]
    d = S.get('B_uo2')
    if d is not None:
        x = d['pitch']
        for key, col, lab, ls in [('eta', MAGENTA, r'$\eta$', '-'), ('eps', AMBER, r'$\varepsilon$', '-'),
                                  ('p', GREEN, r'$p$', '--'), ('f', BLUE, r'$f$', '-.')]:
            ax.plot(x, d[key], color=col, ls=ls, lw=1.6 if key == 'eps' else 1.2, label=lab)
        ax.plot(x, d['p'] * d['f'], color=RED, lw=1.8, label=r'$p\,f$')
        style.mark(ax, P_CP1, None)
        ax.set_xlabel('lattice pitch $a$ (cm)')
        ax.set_ylabel('four-factor value (UO$_2$)')
        ax.set_xlim(7, 61); ax.set_ylim(0.1, 1.5)
        # in the empty band between p (0.95-0.97) and f, p*f (below 0.58 for a > 35 cm)
        ax.legend(loc='center right', bbox_to_anchor=(1.0, 0.475), ncol=2, fontsize=6.6, columnspacing=0.5,
                  handletextpad=0.5)
    style.panel_label(ax, '(c)', x=-0.24)
    for k, o in Copt.items():
        if o:
            print('calibrated', k, {q: o.get(q) for q in ['x_opt', 'x_opt_err', 'k_max', 'chi2_dof']})
    style.save(fig, FIG / 'keff_cp1')
    print(json.dumps(opt, indent=1))

if __name__ == '__main__':
    main()
