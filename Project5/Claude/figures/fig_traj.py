"""Hero figure: neutron histories in the CP-1 graphite lattice and in a PWR rod lattice.

(a) CP-1: histories projected on the x-z plane over the cubic lattice of UO2 lumps
    (a 20.955-cm cube per lump; lumps project onto one square array of circles);
(b) PWR 17x17 lattice: the same, top view (x-y) of fuel/gap/clad/water;
(c) energy versus collision number for all recorded histories in both lattices.
Line colour = log10(E).  Reads the trajectory files written by lattice.f90
(Model B keff runs: x y z E region event; Model A course runs: x y z E event).
usage: python3 -I fig_traj.py [cp1_traj.txt lwr_traj.txt]
"""
import sys, json, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import style
from style import BLUE, RED, GREEN, AMBER, MAGENTA, GREY, INK
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Circle, Rectangle

ROOT = pathlib.Path(__file__).resolve().parent.parent
FIG = ROOT / 'figures'
DEF_CP1 = ROOT / 'runs' / 'keff' / 'B_cp1_tallies_uo2_traj.txt'
DEF_LWR = ROOT / 'runs' / 'keff' / 'B_lwr_tallies_hot_traj.txt'
CMAP = LinearSegmentedColormap.from_list('E', [BLUE, '#6a3fb5', MAGENTA, RED, AMBER])
NORM = Normalize(vmin=-8.0, vmax=1.0)          # log10(E/MeV): 0.01 eV ... 10 MeV
# Model B event codes: 0 born, 1 scatter, 2 capture, 3 fission, 4 surface, 5 leak
# Model A codes:       0 born, 1 scatter, 2 capture in moderator, 6 reached a lump


def read_traj(path):
    H, cur = [], []
    for l in open(path):
        if l.startswith('# history'):
            if cur:
                H.append(np.array(cur))
            cur = []
        elif l.strip() and not l.startswith('#'):
            v = [float(x) for x in l.split()]
            if len(v) == 5:                       # Model A: no region column
                v = v[:4] + [-1.0] + v[4:]
            cur.append(v)
    if cur:
        H.append(np.array(cur))
    return H                                      # columns: x y z E region event


def colored_path(ax, P, E, lw=0.8, alpha=0.95, z=3):
    seg = np.stack([P[:-1], P[1:]], axis=1)
    lc = LineCollection(seg, cmap=CMAP, norm=NORM, linewidths=lw, alpha=alpha, zorder=z, capstyle='round')
    lc.set_array(np.log10(np.maximum(E[:-1], 1e-12)))
    ax.add_collection(lc)
    return lc


def ends(ax, h, i, j, ms=3.0):
    ax.plot(h[0, i], h[0, j], marker='o', ms=ms, mfc='white', mec=INK, mew=0.6, zorder=6, ls='none')
    ev = int(h[-1, 5])
    mk = {2: 'x', 3: '*', 5: '>', 6: 's'}.get(ev, '.')
    col = {2: INK, 3: AMBER, 5: GREY, 6: INK}.get(ev, INK)
    ax.plot(h[-1, i], h[-1, j], marker=mk, ms=ms + (2.2 if ev == 3 else 0.6), color=col, mec=INK, mew=0.6,
            zorder=7, ls='none')


def pick(H, i, j, half, n, seed=7):
    """Histories that stay mostly inside the window, preferring long, varied paths."""
    rng = np.random.default_rng(seed)
    ok = []
    for k, h in enumerate(H):
        inside = np.mean((np.abs(h[:, i]) < half) & (np.abs(h[:, j]) < half))
        if inside > 0.9 and len(h) > 4:
            ok.append(k)
    ok = sorted(ok, key=lambda k: -len(H[k]))
    sel = ok[:max(n * 3, n)]
    rng.shuffle(sel)
    return sorted(sel[:n])


def main():
    style.setup()
    fcp1 = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else DEF_CP1
    flwr = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else DEF_LWR
    Hc, Hl = read_traj(fcp1), read_traj(flwr)
    info = dict(cp1=str(fcp1.name), lwr=str(flwr.name), n_cp1=len(Hc), n_lwr=len(Hl))

    W, Hh = style.COL2, 2.28
    fig = plt.figure(figsize=(W, Hh))
    sq, bot = 1.60, 0.42
    def axes_at(x0, w, h=sq):
        return fig.add_axes([x0 / W, bot / Hh, w / W, h / Hh])
    # (a) CP-1 -----------------------------------------------------------------
    ax = axes_at(0.42, sq)
    a, r = 20.955, 4.375
    half = 2.5 * a
    for ix in range(-3, 4):
        for iz in range(-3, 4):
            ax.add_patch(Circle((ix * a, iz * a), r, fc='#d9d9d9', ec=GREY, lw=0.5, zorder=1))
    sel = pick(Hc, 0, 2, half, 6)
    for k in sel:
        h = Hc[k]
        colored_path(ax, h[:, [0, 2]], h[:, 3], lw=0.75)
        ends(ax, h, 0, 2)
    ax.set_xlim(-half, half); ax.set_ylim(-half, half); ax.set_aspect('equal')
    ax.set_xlabel('$x$ (cm)'); ax.set_ylabel('$z$ (cm)')
    ax.grid(False)
    ax.set_title('CP-1: UO$_2$ in graphite', fontsize=7.6, pad=3)
    style.panel_label(ax, '(a)', x=-0.30, y=1.01)
    info['cp1_selected'] = sel

    # (b) PWR ------------------------------------------------------------------
    ax = axes_at(0.42 + sq + 0.50, sq)
    a = 1.26
    half = 2.5 * a
    ax.add_patch(Rectangle((-half, -half), 2 * half, 2 * half, fc='#eef4fb', ec='none', zorder=0))
    for ix in range(-3, 4):
        for iy in range(-3, 4):
            c = (ix * a, iy * a)
            ax.add_patch(Circle(c, 0.475, fc='#b9b9b9', ec='none', zorder=1))
            ax.add_patch(Circle(c, 0.418, fc='white', ec='none', zorder=1))
            ax.add_patch(Circle(c, 0.4096, fc='#d9d9d9', ec=GREY, lw=0.3, zorder=1))
    sel = pick(Hl, 0, 1, half, 6, seed=11)
    for k in sel:
        h = Hl[k]
        colored_path(ax, h[:, [0, 1]], h[:, 3], lw=0.75)
        ends(ax, h, 0, 1, ms=2.6)
    ax.set_xlim(-half, half); ax.set_ylim(-half, half); ax.set_aspect('equal')
    ax.set_xlabel('$x$ (cm)'); ax.set_ylabel('$y$ (cm)')
    ax.grid(False)
    ax.set_title('PWR: UO$_2$ rods in water', fontsize=7.6, pad=3)
    style.panel_label(ax, '(b)', x=-0.30, y=1.01)
    info['lwr_selected'] = sel

    # (c) energy vs collision number ------------------------------------------
    x_cb = 0.42 + 2 * sq + 0.50 + 0.10
    x_c = x_cb + 0.08 + 0.96
    ax = axes_at(x_c, W - x_c - 0.06)
    stats = {}
    for H, col, lab in [(Hc, BLUE, 'graphite (CP-1)'), (Hl, RED, 'water (PWR)')]:
        maxn = 0
        curves = []
        for h in H:
            ev = h[:, 5]
            keep = (ev == 0) | (ev == 1)              # birth + scatterings
            E = h[keep, 3] * 1e6
            n = np.arange(len(E))
            ax.plot(np.maximum(n, 0.7), E, color=col, lw=0.35, alpha=0.28, zorder=2)
            curves.append(E); maxn = max(maxn, len(E))
        # median energy after n collisions (over histories still alive and not yet absorbed)
        med = []
        for n in range(maxn):
            v = [c[n] for c in curves if len(c) > n]
            med.append(np.median(v) if len(v) >= max(5, len(curves) // 4) else np.nan)
        med = np.array(med)
        ax.plot(np.maximum(np.arange(len(med)), 0.7), med, color=col, lw=1.7, zorder=4, label=lab)
        # collisions to reach thermal (E < 0.625 eV) for each history
        nth = [int(np.argmax(c < 0.625)) for c in curves if np.any(c < 0.625)]
        stats[lab] = dict(n_hist=len(curves), median_coll_to_thermal=float(np.median(nth)) if nth else None,
                          frac_reaching_thermal=len(nth) / max(len(curves), 1))
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xlim(0.7, 1500); ax.set_ylim(5e-3, 2e7)
    ax.axhline(0.625, color=GREY, ls=':', lw=0.9)
    ax.text(150, 0.9, 'Cd cut-off\n0.625 eV', fontsize=6.4, color=GREY, va='bottom')  # beyond the curves
    ax.set_xlabel('collision number')
    ax.set_ylabel('neutron energy (eV)')
    ax.legend(loc='upper right', fontsize=6.6)
    style.panel_label(ax, '(c)', x=-0.30, y=1.01)
    info['stats'] = stats

    cax = axes_at(x_cb, 0.08)
    sm = plt.cm.ScalarMappable(norm=NORM, cmap=CMAP)
    cb = fig.colorbar(sm, cax=cax)
    cb.set_ticks([-8, -6, -4, -2, 0])
    cb.set_ticklabels(['10 meV', '1 eV', '100 eV', '10 keV', '1 MeV'])
    cb.ax.tick_params(labelsize=6.3)
    cax.set_title('$E$', fontsize=7.6, pad=3)
    style.save(fig, FIG / 'trajectories')
    if fcp1 == DEF_CP1:
        (ROOT / 'runs' / 'keff' / 'traj_stats.json').write_text(json.dumps(stats, indent=1))
    print(json.dumps(info, indent=1))


if __name__ == '__main__':
    main()
