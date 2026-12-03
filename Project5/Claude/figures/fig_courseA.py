"""Model A (course model) figures: CP-1 sphere lattice and LWR rod lattice.

Reads runs/courseA/<study>_p*_course.txt (one pitch per file) and writes
figures/courseA_cp1.{pdf,png}, figures/courseA_lwr.{pdf,png} and a JSON
summary of the optima (runs/courseA/optima.json).
"""
import sys, json, pathlib, glob
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import style
from style import BLUE, RED, GREEN, AMBER, MAGENTA, GREY, INK
import matplotlib.pyplot as plt

ROOT = pathlib.Path(__file__).resolve().parent.parent
RUN = ROOT / 'runs' / 'courseA'
FIG = ROOT / 'figures'
P_CP1 = 8.25 * 2.54          # cm (Fermi 1952)
P_PWR = 1.26                 # cm (17x17 PWR)

COLS = ['pitch', 'gap', 'N', 'Phit', 'Pth', 'Pgood', 'Pabs', 'sf', 'esf', 'vsf', 'evsf',
        'ncol', 'path', 'Pres', 'Pfast', 'Pth253']

def load(study):
    rows = []
    for f in sorted(glob.glob(str(RUN / f'{study}_p*_course.txt'))):
        for l in open(f):
            if l.strip() and not l.startswith('#'):
                rows.append([float(x) for x in l.split()])
    a = np.array(sorted(rows))
    return {c: a[:, i] for i, c in enumerate(COLS)} if len(a) else None

def smooth_peak(x, y, w=5):
    """argmax of the raw curve plus a local quadratic fit to locate the peak and its
    'plateau' (points within one combined standard error of the maximum)."""
    i = int(np.argmax(y))
    lo, hi = max(0, i - w), min(len(x), i + w + 1)
    c = np.polyfit(x[lo:hi], y[lo:hi], 2)
    xq = -c[1] / (2 * c[0]) if c[0] < 0 else x[i]
    return x[i], y[i], xq

def optima(d, n):
    out = {}
    for key in ['Pgood', 'Pth', 'sf']:
        y = d[key]
        err = np.sqrt(np.maximum(y * (1 - y), 1e-12) / n) if key != 'sf' else d['esf']
        xr, yr, xq = smooth_peak(d['pitch'], y)
        ymax = yr
        plateau = d['pitch'][y >= ymax - 2 * err[np.argmax(y)]]
        out[key] = dict(raw_argmax=float(xr), max=float(yr), quad_peak=float(xq),
                        plateau=[float(plateau.min()), float(plateau.max())])
    return out

def main():
    style.setup()
    studies = ['cp1_uo2', 'cp1_uo2_fix', 'cp1_metal', 'cp1_metal_fix', 'cp1_uo2_lambert',
               'cp1_uo2_classrng', 'lwr_hot', 'lwr_cold', 'lwr_hot_fix']
    D = {s: load(s) for s in studies}
    summary = {}
    for s, d in D.items():
        if d is None:
            continue
        summary[s] = optima(d, d['N'][0])
        summary[s]['npts'] = int(len(d['pitch']))
    (RUN / 'optima.json').write_text(json.dumps(summary, indent=2))

    # ------------------------------------------------------------- CP-1 figure
    d, df, dm = D['cp1_uo2'], D['cp1_uo2_fix'], D['cp1_metal']
    fig, axs = plt.subplots(1, 2, figsize=(style.COL2, 2.55), gridspec_kw=dict(wspace=0.28))
    ax = axs[0]
    x = d['pitch']
    fast = d['Phit'] - d['Pgood']
    ax.plot(x, fast, color=BLUE, label='fast arrival ($E>500$ eV)')
    ax.plot(x, d['Pabs'], color=GREEN, ls='--', label='captured in graphite')
    ax.plot(x, d['Pgood'], color=RED, lw=1.7, label='slow arrival ($E<500$ eV)')
    ax.plot(x, d['Pth'], color=RED, lw=1.0, ls=(0, (1.2, 1.2)), label='thermal arrival ($E<0.1$ eV)')
    xq = summary['cp1_uo2']['Pgood']['quad_peak']
    style.mark(ax, P_CP1, 'CP-1', ytext=0.80, dx=0.9)
    ax.axvline(xq, color=RED, lw=0.8, ls=':', zorder=1)
    ax.text(xq + 0.9, 0.80, f'optimum\n{xq:.1f} cm', transform=ax.get_xaxis_transform(),
            ha='left', va='top', fontsize=7.0, color=RED)
    ax.set_xlim(8, 100); ax.set_ylim(0, 1.18)
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel('lattice pitch $a$ (cm)')
    ax.set_ylabel('fraction of source neutrons')
    ax.legend(loc='upper right', ncol=2, fontsize=6.6, columnspacing=0.9, handlelength=1.6,
              bbox_to_anchor=(1.01, 1.02))
    style.panel_label(ax, '(a)')

    ax = axs[1]
    for dd, col, lab, ls in [(d, RED, 'UO$_2$ lumps', '-'),
                             (df, RED, 'UO$_2$ lumps, ATAN2 kinematics', '--'),
                             (dm, BLUE, 'metal lumps', '-'),
                             (D['cp1_metal_fix'], BLUE, 'metal lumps, ATAN2 kinematics', '--')]:
        if dd is None:
            continue
        ax.plot(dd['pitch'], dd['sf'], color=col, ls=ls, label=lab, lw=1.3 if ls == '-' else 1.1)
        j = int(np.argmax(dd['sf']))
        ax.plot(dd['pitch'][j], dd['sf'][j], 'o', color=col, ms=3.5, mfc='white', mew=1.0)
    style.mark(ax, P_CP1, 'CP-1', ytext=0.985, dx=0.9)
    ax.set_xlim(8, 100); ax.set_ylim(0, 470)
    ax.set_xlabel('lattice pitch $a$ (cm)')
    ax.set_ylabel(r'$\langle\sigma_f^{235}\rangle$ at arrival (b per source neutron)')
    ax.legend(loc='upper right')
    style.panel_label(ax, '(b)')
    style.save(fig, FIG / 'courseA_cp1')

    # ------------------------------------------------------------- LWR figure
    if D['lwr_hot'] is not None:
        fig, ax = plt.subplots(figsize=(style.COL1, 2.4))
        for dd, col, lab, ls in [(D['lwr_cold'], BLUE, r'cold water (1.00 g cm$^{-3}$)', '-'),
                                 (D['lwr_hot'], RED, r'hot water (0.70 g cm$^{-3}$)', '-')]:
            if dd is None:
                continue
            ax.plot(dd['pitch'], dd['Pgood'], color=col, ls=ls, label=lab + ', $E<500$ eV')
            ax.plot(dd['pitch'], dd['Pth'], color=col, ls=':', lw=1.0)
            xr, yr, xq = smooth_peak(dd['pitch'], dd['Pgood'])
            ax.plot([xq], [np.interp(xq, dd['pitch'], dd['Pgood'])], 'o', ms=3.6, mfc='white', mec=col, mew=1.0,
                    zorder=5)
        style.mark(ax, P_PWR, 'PWR\n1.26 cm', ytext=0.97, dx=0.06)
        ax.set_xlabel('rod pitch $a$ (cm)'); ax.set_ylabel('fraction of source neutrons')
        ax.plot([], [], color=GREY, ls=':', lw=1.0, label='dotted: thermal ($E<0.1$ eV)')
        ax.set_xlim(0.9, 8); ax.set_ylim(0, 0.62)
        ax.legend(loc='upper right', fontsize=6.4, handlelength=1.5)
        style.save(fig, FIG / 'courseA_lwr')
    combined(D, summary)
    print(json.dumps(summary, indent=1))


def combined(D, summary):
    """Three-panel full-width version for the report: (a) CP-1 fates, (b) <sigma_f>, (c) PWR."""
    d, df, dm = D['cp1_uo2'], D['cp1_uo2_fix'], D['cp1_metal']
    fig, axs = plt.subplots(1, 3, figsize=(style.COL2, 2.35), gridspec_kw=dict(wspace=0.36))
    ax = axs[0]
    x = d['pitch']
    ax.plot(x, d['Phit'] - d['Pgood'], color=BLUE, label='fast ($E>500$ eV)')
    ax.plot(x, d['Pgood'], color=RED, lw=1.7, label='slow ($E<500$ eV)')
    ax.plot(x, d['Pabs'], color=GREEN, ls='--', label='captured in C')
    ax.plot(x, d['Pth'], color=RED, lw=1.0, ls=(0, (1.2, 1.2)), label='thermal ($E<0.1$ eV)')
    xq = summary['cp1_uo2']['Pgood']['quad_peak']
    style.mark(ax, P_CP1, 'CP-1', ytext=0.74, dx=1.0, fontsize=6.6)
    ax.plot([xq], [np.interp(xq, x, d['Pgood'])], 'o', ms=3.6, mfc='white', mec=RED, mew=1.0, zorder=5)
    ax.set_xlim(8, 100); ax.set_ylim(0, 1.32)
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel('lattice pitch $a$ (cm)')
    ax.set_ylabel('fraction of source neutrons')
    ax.legend(loc='upper center', ncol=2, fontsize=6.0, columnspacing=0.8, handlelength=1.5,
              bbox_to_anchor=(0.5, 1.03), frameon=True, facecolor='white', edgecolor='none', framealpha=1.0)
    style.panel_label(ax, '(a)', x=-0.25)
    ax = axs[1]
    for dd, col, lab, ls in [(d, RED, 'UO$_2$', '-'), (df, RED, 'UO$_2$, ATAN2', '--'),
                             (dm, BLUE, 'metal', '-'), (D['cp1_metal_fix'], BLUE, 'metal, ATAN2', '--')]:
        if dd is None:
            continue
        ax.plot(dd['pitch'], dd['sf'], color=col, ls=ls, label=lab, lw=1.3 if ls == '-' else 1.1)
        j = int(np.argmax(dd['sf']))
        ax.plot(dd['pitch'][j], dd['sf'][j], 'o', color=col, ms=3.3, mfc='white', mew=1.0)
    style.mark(ax, P_CP1, 'CP-1', ytext=0.985, dx=1.0, fontsize=6.6)
    ax.set_xlim(8, 100); ax.set_ylim(0, 470)
    ax.set_xlabel('lattice pitch $a$ (cm)')
    ax.set_ylabel(r'$\langle\sigma_f^{235}\rangle$ at arrival (b)')
    ax.legend(loc='upper right', fontsize=6.3)
    style.panel_label(ax, '(b)', x=-0.25)
    ax = axs[2]
    for dd, col, lab in [(D['lwr_cold'], BLUE, r'cold, 1.00 g/cm$^3$'), (D['lwr_hot'], RED, r'hot, 0.70 g/cm$^3$')]:
        if dd is None:
            continue
        ax.plot(dd['pitch'], dd['Pgood'], color=col, label=lab)
        ax.plot(dd['pitch'], dd['Pth'], color=col, ls=':', lw=1.0)
        xr, yr, xq = smooth_peak(dd['pitch'], dd['Pgood'])
        ax.plot([xq], [np.interp(xq, dd['pitch'], dd['Pgood'])], 'o', ms=3.3, mfc='white', mec=col, mew=1.0,
                zorder=5)
    style.mark(ax, P_PWR, 'PWR', ytext=0.97, dx=0.08, fontsize=6.6)
    from matplotlib.lines import Line2D
    from matplotlib.legend_handler import HandlerTuple
    hs, ls_ = ax.get_legend_handles_labels()
    th = (Line2D([], [], color=BLUE, ls=':', lw=1.0), Line2D([], [], color=RED, ls=':', lw=1.0))
    ax.set_xlim(0.9, 8); ax.set_ylim(0, 0.62)
    ax.set_xlabel('rod pitch $a$ (cm)'); ax.set_ylabel('fraction arriving slow')
    ax.legend(hs + [th], ls_ + ['thermal ($E<0.1$ eV)'], loc='upper right', fontsize=6.3, handlelength=1.8,
              handler_map={tuple: HandlerTuple(ndivide=None, pad=0.2)})
    style.panel_label(ax, '(c)', x=-0.25)
    style.save(fig, FIG / 'courseA')

if __name__ == '__main__':
    main()
