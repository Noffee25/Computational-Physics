"""The ATAN folding in the class ELOSS and what it does to moderation.
(a) lab-angle distribution for carbon, (b) the Part-1 slab figure of merit with
class vs corrected kinematics, (c) Fermi age of graphite vs experiment.
Writes figures/moderation.{pdf,png} and runs/validation/moderation.json.
"""
import sys, json, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import style
from style import BLUE, RED, GREEN, AMBER, MAGENTA, GREY, INK
import matplotlib.pyplot as plt

ROOT = pathlib.Path(__file__).resolve().parent.parent
VAL = ROOT / 'runs' / 'validation'
MIG = ROOT / 'runs' / 'migrate'
FIG = ROOT / 'figures'
PROJ = ROOT.parent

# measured graphite (rho = 1.60 g/cc) ages, scaled to rho = 1.62 by (1.60/1.62)^2;
# values are filled from research/moderator_constants.md (see REF below)
REF = json.loads((ROOT / 'figures' / 'refvalues.json').read_text()) if (ROOT / 'figures' / 'refvalues.json').exists() else {}

def read_migrate(path):
    out = {}
    for l in open(path):
        if l.startswith('#') or '=' not in l:
            continue
        k, v = l.split('=', 1)
        out[k.strip()] = [float(x) for x in v.split()[:2]]
    return out

def main():
    style.setup()
    fig, axs = plt.subplots(1, 3, figsize=(style.COL2, 2.25), gridspec_kw=dict(wspace=0.38))
    # (a) angular distribution, carbon
    ax = axs[0]
    h = np.loadtxt(VAL / 'eloss_hist_A12.txt')
    mu, w = h[:, 0], h[1, 0] - h[0, 0]
    edges = np.append(mu - w / 2, mu[-1] + w / 2)
    ax.stairs(h[:, 1], edges, color=RED, lw=1.4, label='class ELOSS (ATAN)')
    ax.stairs(h[:, 2], edges, color=BLUE, lw=1.4, ls='--', label='ELOSSF (ATAN2)')
    ax.stairs(h[:, 3], edges, color=INK, lw=0.9, ls=':', label='exact, isotropic CM')
    ax.set_xlabel(r'lab cosine $\mu_{\rm lab}$ (n + $^{12}$C)')
    ax.set_ylabel('probability density')
    ax.set_xlim(-1, 1); ax.set_ylim(0, 1.55)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0, 1.25])
    ax.legend(loc='upper left', fontsize=6.6, bbox_to_anchor=(0.0, 1.02))
    style.panel_label(ax, '(a)', x=-0.24)

    # (b) slab: P(exit below 500 eV) vs D
    ax = axs[1]
    u = np.loadtxt(PROJ / 'Data' / 'findOptimalD.out')
    f = np.loadtxt(VAL / 'slab_hq_fixed_slab.txt')
    D = u[:, 4]
    ax.plot(D, u[:, 3], color=RED, lw=1.2, label='Part 1 (class ELOSS)')
    ax.plot(f[:, 0], f[:, 4], color=BLUE, lw=1.2, ls='--', label='ATAN2 kinematics')
    iu, jf = int(np.argmax(u[:, 3])), int(np.argmax(f[:, 4]))
    ax.plot(D[iu], u[iu, 3], 'o', color=RED, mfc='white', ms=3.5)
    ax.plot(f[jf, 0], f[jf, 4], 'o', color=BLUE, mfc='white', ms=3.5)
    ax.set_xlabel('slab thickness $D$ (cm)')
    ax.set_ylabel(r'$P$(exit with $E<500$ eV)')
    ax.set_xlim(0, 250); ax.set_ylim(0, 0.3)
    ax.legend(loc='lower right', fontsize=6.6)
    style.panel_label(ax, '(b)', x=-0.24)

    # (c) Fermi age
    ax = axs[2]
    out = {'slab_opt_D_class': float(D[iu]), 'slab_opt_D_fix': float(f[jf, 0]),
           'slab_max_class': float(u[iu, 3]), 'slab_max_fix': float(f[jf, 4])}
    labels = {'tau_to_ 1.000E-03': '1 keV', 'tau_to_ 1.460E-06': '1.46 eV\n(In)',
              'tau_to_ 6.250E-07': '0.625 eV\n(Cd)', 'tau_to_ 1.000E-07': '0.1 eV\n(thermal)'}
    for fix, col, mk, lab in [('false', RED, 'o', 'class ELOSS'), ('true', BLUE, 's', 'ATAN2')]:
        m = read_migrate(MIG / f'graphite_fix_{fix}_migrate.txt')
        x = np.arange(len(labels))
        y = [m[k][0] for k in labels]
        ax.plot(x, y, marker=mk, color=col, ls='-', lw=1.0, ms=3.6, mfc='white', label=lab)
        out[f'graphite_tau_{fix}'] = {labels[k].split()[0]: m[k] for k in labels}
        out[f'graphite_L2_{fix}'] = m['L2_thermal']
    if 'graphite_age_In' in REF:
        r = REF['graphite_age_In']
        ax.errorbar([1], [r['value']], yerr=[[r['value'] - r['lo']], [r['hi'] - r['value']]],
                    marker='*', ms=7, color=GREEN, ls='none', capsize=2, label='measured', zorder=5)
    if 'graphite_age_th' in REF:
        r = REF['graphite_age_th']
        ax.errorbar([3], [r['value']], yerr=[[r['value'] - r['lo']], [r['hi'] - r['value']]],
                    marker='*', ms=7, color=GREEN, ls='none', capsize=2, zorder=5)
    ax.set_xticks(range(len(labels))); ax.set_xticklabels(list(labels.values()), fontsize=6.6)
    ax.set_ylabel(r'Fermi age $\tau$ to energy $E$ (cm$^2$)')
    ax.set_ylim(0, 720)
    ax.set_xlim(-0.35, 3.35)
    ax.legend(loc="lower right", fontsize=6.6, markerscale=0.75, handletextpad=0.6)  # clear of the curves
    style.panel_label(ax, '(c)', x=-0.24)
    style.save(fig, FIG / 'moderation')
    (VAL / 'moderation.json').write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=1))

if __name__ == '__main__':
    main()
