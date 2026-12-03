"""Model B, PWR rod lattice: k_inf versus pitch, four factors, water-density (void)
and fuel-temperature (Doppler) dependence.
Writes figures/keff_lwr.{pdf,png} and runs/keff/lwr_optima.json.
"""
import sys, json, pathlib, re
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import style
from style import BLUE, RED, GREEN, AMBER, MAGENTA, GREY, INK
import matplotlib.pyplot as plt
from fig_keff_cp1 import read_summary, peak

ROOT = pathlib.Path(__file__).resolve().parent.parent
RUN = ROOT / 'runs' / 'keff'
FIG = ROOT / 'figures'
P_PWR = 1.26
AVOG = 0.6022140857          # 1e24 / mol, so N in atoms/(b cm)
R_F, R_C = 0.4096, 0.4750
RHO_F, ENR = 10.257, 0.031


def h_over_u(pitch, rho_w, enr=ENR, rho_f=RHO_F, rf=R_F, rc=R_C):
    a = (enr / 235.0439) / (enr / 235.0439 + (1 - enr) / 238.0508)
    mu = a * 235.0439 + (1 - a) * 238.0508
    nu = rho_f * AVOG / (mu + 2 * 15.9994)
    nh = 2 * rho_w * AVOG / 18.0153
    vm = pitch ** 2 - np.pi * rc ** 2
    vf = np.pi * rf ** 2
    return nh * vm / (nu * vf)


def load(pattern, key='pitch'):
    rows = [read_summary(f) for f in sorted(RUN.glob(pattern))]
    if not rows:
        return None
    rows.sort(key=lambda s: s[key])
    d = {key: np.array([r[key] for r in rows])}
    for k in ['kinf', 'eta', 'f', 'p', 'eps', 'cap238', 'cap238_res', 'abs_mod', 'abs_clad', 'tau_th', 'L2_th',
              'M2_tot']:
        d[k] = np.array([r[k][0] for r in rows]); d['e' + k] = np.array([r[k][1] for r in rows])
    d['rows'] = rows
    return d


def main():
    style.setup()
    S = {k: load(f'{k}_p*_summary.txt') for k in ['B_lwr_hot', 'B_lwr_cold', 'B_lwr_hot_fix', 'B_lwr_nat',
                                                    'B_lwr_maxwell']}
    opt = {}
    for k, d in S.items():
        if d is None or len(d['pitch']) < 6:
            continue
        o = peak(d, w=4)
        rho = d['rows'][0]['rho_mod']
        o['rho_w'] = rho
        o['HU_opt'] = float(h_over_u(o['x_opt'], rho)) if np.isfinite(o['x_opt']) else None
        o['HU_pwr'] = float(h_over_u(P_PWR, rho))
        j = int(np.argmin(abs(d['pitch'] - P_PWR)))
        if abs(d['pitch'][j] - P_PWR) < 1e-3:
            o['at_pwr'] = {q: [float(d[q][j]), float(d['e' + q][j])] for q in ['kinf', 'eta', 'f', 'p', 'eps']}
            o['dk_to_opt'] = float(o['k_max'] - d['kinf'][j])
        opt[k] = o

    fig, axs = plt.subplots(2, 2, figsize=(style.COL2, 3.95), gridspec_kw=dict(wspace=0.25, hspace=0.64))
    # (a) k_inf vs pitch -------------------------------------------------------
    ax = axs[0, 0]
    for key, col, ls, mk, lab in [('B_lwr_cold', BLUE, '--', 's', 'cold, 3.1%'),
                                  ('B_lwr_hot', RED, '-', 'o', 'hot, 3.1%'),
                                  ('B_lwr_hot_fix', AMBER, ':', None, r'hot, ATAN2'),
                                  ('B_lwr_nat', GREEN, '-.', 'd', 'cold, natural U')]:
        d = S.get(key)
        if d is None:
            continue
        ax.errorbar(d['pitch'], d['kinf'], yerr=d['ekinf'], color=col, ls=ls, lw=1.6 if col == AMBER else 1.2,
                    marker=mk, ms=2.2, mfc='white', mew=0.7, capsize=0, label=lab)
        if key in opt:                        # the ATAN2 maximum sits on top of the class one: draw it smaller
            ax.plot(opt[key]['x_opt'], opt[key]['k_max'], marker='v', color=col, ms=2.6 if col == AMBER else 4.5,
                    zorder=6 if col == AMBER else 5)
    ax.axhline(1.0, color=GREY, lw=0.7)
    style.mark(ax, P_PWR, '17$\\times$17\nPWR', ytext=0.21, dx=-0.03, ha='right')
    ax.set_xlabel('rod pitch $a$ (cm)')
    ax.set_ylabel(r'$k_\infty$')
    ax.set_xlim(0.95, 3.1); ax.set_ylim(0.58, 1.55)
    ax.legend(loc='lower right', fontsize=6.4, labelspacing=0.25, borderpad=0.35, handlelength=2.6,
              framealpha=0.95)
    style.panel_label(ax, '(a)')
    d = S.get('B_lwr_hot')
    if d is not None:                         # secondary axis: H/U at hot density
        sec = ax.secondary_xaxis('top', functions=(lambda x: h_over_u(np.maximum(x, R_C * np.sqrt(np.pi) + 1e-3), 0.70),
                                                   lambda hu: np.interp(hu, h_over_u(np.linspace(0.9, 4, 400), 0.70),
                                                                        np.linspace(0.9, 4, 400))))
        sec.set_xlabel('H/U atom ratio (hot)', fontsize=7.5, labelpad=2)
        sec.tick_params(labelsize=6.8)

    # (b) four factors, hot ----------------------------------------------------
    ax = axs[0, 1]
    if d is not None:
        x = d['pitch']
        for key, col, lab, ls in [('eta', MAGENTA, r'$\eta$', '-'), ('eps', AMBER, r'$\varepsilon$', '-'),
                                  ('p', GREEN, r'$p$', '--'), ('f', BLUE, r'$f$', '-.')]:
            ax.plot(x, d[key], color=col, ls=ls, lw=1.6 if key == 'eps' else 1.2, label=lab)
        ax.plot(x, d['p'] * d['f'], color=RED, lw=1.8, label=r'$p\,f$')
        style.mark(ax, P_PWR, None)
        ax.set_xlim(0.95, 3.1)
        ax.set_xlabel('rod pitch $a$ (cm)  [hot]')
        ax.set_ylabel('four-factor value')
        ax.set_ylim(0.15, 2.2)
        ax.legend(loc='center right', bbox_to_anchor=(1.0, 0.63), ncol=3, fontsize=6.8, columnspacing=1.0,
                  handlelength=2.2)
    style.panel_label(ax, '(b)')

    # (c) water density at fixed pitch ----------------------------------------
    ax = axs[1, 0]
    void = {}
    for p, col, mk in [(1.26, RED, 'o'), (1.60, AMBER, 's'), (2.00, BLUE, 'd')]:
        dv = load(f'B_lwr_void_p{p:05.2f}_rho*_summary.txt', key='rho_mod')
        if dv is None:
            continue
        ax.errorbar(dv['rho_mod'], dv['kinf'], yerr=dv['ekinf'], color=col, marker=mk, ms=2.6, mfc='white', mew=0.8,
                    lw=1.2 if col != AMBER else 1.6, capsize=0, label=f'$a$ = {p:.2f} cm')
        # local slope at the hot density: weighted cubic over 0.4-1.0 g/cm3 only (a single cubic over the
        # whole 0.1-1.0 range does not follow the points, chi2/dof of 60-400, and biases the derivative)
        sel = (dv['rho_mod'] > 0.35) & (dv['rho_mod'] < 1.05)
        x, y, e = dv['rho_mod'][sel], dv['kinf'][sel], dv['ekinf'][sel]
        c, C = np.polyfit(x, y, 3, w=1 / e, cov='unscaled')
        chi2 = float(np.sum(((np.polyval(c, x) - y) / e) ** 2) / max(1, len(x) - 4))
        g = np.array([3 * 0.70 ** 2, 2 * 0.70, 1.0, 0.0])
        dk = np.polyval(np.polyder(c), 0.70)
        edk = float(np.sqrt(g @ C @ g * max(1.0, chi2)))
        # cross-check: central difference over the neighbouring densities 0.6 and 0.8
        i6, i8 = np.argmin(abs(dv['rho_mod'] - 0.6)), np.argmin(abs(dv['rho_mod'] - 0.8))
        cd = (dv['kinf'][i8] - dv['kinf'][i6]) / (dv['rho_mod'][i8] - dv['rho_mod'][i6])
        void[f'{p:.2f}'] = dict(dk_drho_at_0p70=float(dk), dk_drho_err=edk, chi2_dof=chi2, central_diff=float(cd),
                                fit='weighted cubic, 0.4-1.0 g/cm3', rho=dv['rho_mod'].tolist(),
                                k=dv['kinf'].tolist(), ek=dv['ekinf'].tolist())
    ax.axvline(0.70, color=GREY, ls=':', lw=1.0)
    ax.text(0.68, 0.03, 'hot full\npower', transform=ax.get_xaxis_transform(), fontsize=6.8, color=GREY,
            va='bottom', ha='right')
    ax.set_xlabel(r'water density $\rho_w$ (g/cm$^3$)')
    ax.set_ylabel(r'$k_\infty$')
    ax.legend(loc='lower right')
    style.panel_label(ax, '(c)')
    opt['void'] = void

    # (d) Doppler --------------------------------------------------------------
    ax = axs[1, 1]
    dop = {}
    for p, col, mk in [(1.26, RED, 'o'), (1.60, AMBER, 's')]:
        rows = [read_summary(f) for f in sorted(RUN.glob(f'B_lwr_doppler_p{p:05.2f}_T*_summary.txt'))]
        if not rows:
            continue
        T = np.array([float(r['tfuel']) for r in rows]); k = np.array([r['kinf'][0] for r in rows])
        ek = np.array([r['kinf'][1] for r in rows]); o = np.argsort(T); T, k, ek = T[o], k[o], ek[o]
        ax.errorbar(np.sqrt(T), k, yerr=ek, color=col, marker=mk, ms=2.8, mfc='white', mew=0.8,
                    lw=1.2 if col != AMBER else 1.6, capsize=1.2, label=f'$a$ = {p:.2f} cm')
        c = np.polyfit(np.sqrt(T), k, 1, w=1 / ek)
        # Doppler coefficient (1/k dk/dT) at 900 K in pcm/K
        alpha = c[0] / (2 * np.sqrt(900.0)) / np.polyval(c, np.sqrt(900.0)) * 1e5
        dop[f'{p:.2f}'] = dict(T=T.tolist(), k=k.tolist(), ek=ek.tolist(), alpha_pcm_per_K_900=float(alpha),
                               defect_pcm_293_1200=float((k[-1] - k[0]) / (k[-1] * k[0]) * 1e5))
        i6, i9 = np.argmin(abs(T - 600)), np.argmin(abs(T - 900))
        if abs(T[i6] - 600) < 1 and abs(T[i9] - 900) < 1:      # Mosteller's definition: (rho_900 - rho_600)/300 K
            dr = (1 / k[i6] - 1 / k[i9]) / 300.0 * 1e5
            edr = np.hypot(ek[i6] / k[i6] ** 2, ek[i9] / k[i9] ** 2) / 300.0 * 1e5
            dop[f'{p:.2f}'].update(mosteller_pcm_per_K=float(dr), mosteller_err=float(edr))
    ax.set_xlabel(r'$\sqrt{T_{\rm fuel}}$ (K$^{1/2}$)')
    ax.set_ylabel(r'$k_\infty$')
    ax.legend(loc='center right', bbox_to_anchor=(1.0, 0.62))
    sec = ax.secondary_xaxis('top', functions=(lambda s: s ** 2, lambda t: np.sqrt(np.maximum(t, 0))))
    sec.set_xticks([300, 600, 900, 1200]); sec.set_xlabel('$T_{\\rm fuel}$ (K)', fontsize=7.5, labelpad=2, loc='right')
    sec.tick_params(labelsize=6.8)
    style.panel_label(ax, '(d)')
    opt['doppler'] = dop

    style.save(fig, FIG / 'keff_lwr')
    (RUN / 'lwr_optima.json').write_text(json.dumps(opt, indent=2))
    print(json.dumps({k: v for k, v in opt.items() if k not in ('void', 'doppler')}, indent=1))
    print('void', {k: v['dk_drho_at_0p70'] for k, v in void.items()})
    print('doppler', {k: (v['alpha_pcm_per_K_900'], v['defect_pcm_293_1200']) for k, v in dop.items()})


if __name__ == '__main__':
    main()
