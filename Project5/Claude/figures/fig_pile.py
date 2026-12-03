"""CP-1 rebuilt layer by layer (Model B, finite pile).

(a) k_eff versus number of completed layers: Monte Carlo (this work) and the
    one-group reading of Fermi's measurements, k_eff = k_inf / (1 + M^2 (pi/R_eff)^2)
    with k_inf = 1.054 and M^2 = 690 cm^2 (Fermi 1952, p. 540 and Table VI);
(b) Fermi's approach-to-critical observable R_eff^2/A (Table I) and the Monte Carlo
    prediction R_eff^2 (1 - k_eff)/k_eff (one-group, uniform natural source), with
    one fitted normalization;
(c) thermal-flux map of the as-built 57-layer pile (rho, z).
Writes figures/pile.{pdf,png} and runs/pile/pile_results.json.
"""
import sys, json, pathlib, csv
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import style
from style import BLUE, RED, GREEN, AMBER, MAGENTA, GREY, INK
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from fig_keff_cp1 import read_summary

ROOT = pathlib.Path(__file__).resolve().parent.parent
RUN = ROOT / 'runs' / 'pile'
FIG = ROOT / 'figures'
H = 10.4775
ZBOT = -15.71625
FT = 30.48
K_FERMI, M2_FERMI = 1.054, 690.0


def fermi_table():
    rows = []
    for l in open(ROOT / 'research' / 'fermi1952_table1_approach.csv'):
        if l.startswith('#') or l.startswith('layer'):
            continue
        a = l.strip().split(',')
        rows.append((int(a[0]), float(a[2]), float(a[3]) if a[3] else np.nan))
    L = np.array([r[0] for r in rows]); R = np.array([r[1] for r in rows]); X = np.array([r[2] for r in rows])
    return L, R, X


def load(study):
    out = []
    for f in sorted(RUN.glob(f'{study}_L*_summary.txt')):
        s = read_summary(f)
        out.append((int(s['pile_layers']), s['kinf'][0], s['kinf'][1], s))
    out.sort()
    if not out:
        return None
    return dict(L=np.array([o[0] for o in out]), k=np.array([o[1] for o in out]),
                ek=np.array([o[2] for o in out]), rows=[o[3] for o in out])


def crossing(L, k, ek):
    """Layer where k_eff = 1, interpolated in the data, never extrapolated.

    Uses the points with |k - 1| < 0.02 (0.035 if fewer than three), with a weighted
    quadratic when five or more points are available and a straight line otherwise.
    Returns None unless k = 1 is bracketed by the data. Error by bootstrap.
    The slope dk/dL at the crossing is also returned."""
    for half in (0.02, 0.035):
        m = np.abs(k - 1) < half
        if m.sum() >= 3:
            break
    if m.sum() < 2 or not (k[m].min() < 1 < k[m].max()):
        return None
    deg = 2 if m.sum() >= 5 else 1
    rng = np.random.default_rng(3)
    def lc(kk):
        c = np.polyfit(L[m], kk[m], deg, w=1 / ek[m])
        r = np.roots(np.polyadd(c, [-1.0] if deg == 1 else [0, 0, -1.0]))
        r = r[np.isreal(r)].real
        r = r[(r >= L[m].min() - 1) & (r <= L[m].max() + 1)]
        return (float(r[0]) if len(r) else np.nan), c
    x0, c = lc(k)
    bs = np.array([lc(k + rng.normal(0, ek))[0] for _ in range(500)])
    bs = bs[np.isfinite(bs)]
    slope = float(np.polyval(np.polyder(c), x0))
    return dict(L_crit=float(x0), err=float(np.std(bs)), slope_per_layer=slope,
                k57=float(np.polyval(c, 57.0)) if L[m].min() <= 57 <= L[m].max() else None,
                npts=int(m.sum()), deg=deg)


def end_slope(L, k, ek, lo=51, hi=57):
    """Weighted straight-line slope dk/dL over the last layers built (lo..hi), with its error."""
    m = (L >= lo) & (L <= hi)
    if m.sum() < 3:
        return None
    w = 1 / ek[m] ** 2
    x, y = L[m].astype(float), k[m]
    xm = np.sum(w * x) / np.sum(w)
    sxx = np.sum(w * (x - xm) ** 2)
    b = float(np.sum(w * (x - xm) * (y - np.sum(w * y) / np.sum(w))) / sxx)
    return dict(slope=b, err=float(1 / np.sqrt(sxx)), lo=lo, hi=hi, npts=int(m.sum()))


def layer_at(L, k, target):
    """First layer where the (increasing) k_eff(L) reaches target, by linear interpolation."""
    for i in range(len(L) - 1):
        if k[i] <= target <= k[i + 1]:
            return float(L[i] + (target - k[i]) * (L[i + 1] - L[i]) / (k[i + 1] - k[i]))
    return None


def r_eff_fermi(L, Lt, Rt):
    return np.interp(L, Lt, Rt)


def main():
    style.setup()
    Lt, Rt, Xt = fermi_table()
    S = {k: load(k) for k in ['P_build', 'P_build_agot', 'P_build_cls', 'P_best', 'P_cal']}
    res = {}
    fig = plt.figure(figsize=(style.COL2, 2.75))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 0.92], wspace=0.36)
    # (a) ---------------------------------------------------------------
    ax = fig.add_subplot(gs[0])
    Lf = np.linspace(15, 57, 200)
    kf = K_FERMI / (1 + M2_FERMI * (np.pi / r_eff_fermi(Lf, Lt, Rt)) ** 2)
    ax.plot(Lf, kf, color=GREY, lw=1.0, ls='--', label='Fermi, one-group')
    for key, col, mk, ls, lab, show in [
            ('P_build', BLUE, 'o', '-', 'class carbon', True),
            ('P_build_cls', AMBER, 'd', ':', 'class carbon, class ELOSS', True),
            ('P_best', MAGENTA, '^', '--', r'$\bar\sigma_a^{\rm C}=4.07$ mb', True),
            ('P_cal', GREEN, 'v', '-', 'calibrated graphite', True),
            ('P_build_agot', RED, 's', '-.', 'AGOT-like, class thermal', False)]:
        d = S.get(key)
        if d is None:
            continue
        if show:
            ax.errorbar(d['L'], d['k'], yerr=d['ek'], color=col, marker=mk, ms=2.8, mfc='white', mew=0.8,
                        ls=ls, lw=1.6 if col == AMBER else 1.1, capsize=0, label=lab)
        c = crossing(d['L'], d['k'], d['ek'])
        res[key] = dict(L=d['L'].tolist(), k=d['k'].tolist(), ek=d['ek'].tolist(), crossing=c,
                        end_slope=end_slope(d['L'], d['k'], d['ek']),
                        # layer at which this pile would go critical if its k_inf were 1% higher
                        L_crit_plus1pct=layer_at(d['L'], d['k'], 1 / 1.01),
                        cells=[r.get('pile_cells') for r in d['rows']])
    ax.axhline(1.0, color=INK, lw=0.6)
    ax.plot([57], [1.0006], marker='*', ms=9, color=INK, mec='white', mew=0.5, ls='none', zorder=6,
            label='CP-1, Dec. 2, 1942')
    ax.set_xlabel('completed layers')
    ax.set_ylabel(r'$k_{\rm eff}$')
    ax.set_xlim(13, 64)
    ax.legend(loc='lower right', fontsize=6.4)
    style.panel_label(ax, '(a)', x=-0.22)

    # (b) ---------------------------------------------------------------
    ax = fig.add_subplot(gs[1])
    good = np.isfinite(Xt)           # (layer 41: A is misprinted, R^2/A = 98 is consistent)
    ax.plot(Lt[good], Xt[good], 'o', color=INK, ms=3.2, mfc=INK, label='Fermi, Table I', zorder=5)
    d = S.get('P_cal') or S.get('P_build')
    if d is not None:
        R = r_eff_fermi(d['L'], Lt, Rt)
        Y = R ** 2 * (1 - d['k']) / d['k']
        eY = R ** 2 * d['ek'] / d['k'] ** 2
        mfit = np.isin(d['L'], Lt[good])
        if mfit.sum() >= 3:
            Xi = np.interp(d['L'][mfit], Lt[good], Xt[good])
            C = float(np.sum(Xi * Y[mfit]) / np.sum(Y[mfit] ** 2))
        else:
            C = 1.0
        ax.errorbar(d['L'], C * Y, yerr=C * eY, color=BLUE, marker='o', ms=2.6, mfc='white', mew=0.8, lw=1.1,
                    capsize=0, label=r'MC: $C\,R_{\rm eff}^2(1-k)/k$')
        res['R2A_fit_C'] = C
    ax.axhline(0, color=INK, lw=0.6)
    ax.set_xlabel('completed layers')
    ax.set_ylabel(r'$R_{\rm eff}^2/A$  (cm$^2$ min)')
    ax.set_xlim(13, 64)
    ax.set_ylim(-40, 430)
    ax.legend(loc='upper right', fontsize=6.4)
    style.panel_label(ax, '(b)', x=-0.22)

    # (c) ---------------------------------------------------------------
    ax = fig.add_subplot(gs[2])
    f = RUN / 'P_map_L57_pilemap.txt'
    if f.exists():
        hdr = open(f).readline().split('=')[1].split()
        rmax, zmin, zmax, n = float(hdr[0]), float(hdr[1]), float(hdr[2]), int(hdr[3])
        A = np.loadtxt(f, comments='#')
        F = np.zeros((n, n))
        for ir, iz, th, epi, fast in A:
            F[int(iz) - 1, int(ir) - 1] = th
        # bin volumes 2 pi rho drho dz; statistics: importance weights of one-group perturbation
        # theory (adjoint = flux), share of int phi^2 dV in the metal sphere and in the last layers
        dr, dz = rmax / n, (zmax - zmin) / n
        rr = (np.arange(n) + 0.5) * dr; zz = zmin + (np.arange(n) + 0.5) * dz
        V = 2 * np.pi * rr[None, :] * dr * dz * np.ones((n, 1))
        RR, ZZ = np.meshgrid(rr, zz)
        w2 = F ** 2 * V; body = F > 0
        metal = np.hypot(RR, ZZ - (ZBOT + 309.0)) < 165.0
        top = ZZ > ZBOT + 50 * H
        near_axis = rr < 50.0
        axial = (F[:, near_axis] * V[:, near_axis]).sum(1) / V[:, near_axis].sum(1)
        kz = int(np.argmax(axial))
        res['map'] = dict(rmax=rmax, zmin=zmin, zmax=zmax, n=n,
                          peak_z=float(zz[kz]), peak_layer=float((zz[kz] - ZBOT) / H),
                          imp_metal=float(w2[metal].sum() / w2.sum()), vol_metal=float(V[metal & body].sum() / V[body].sum()),
                          imp_top=float(w2[top].sum() / w2.sum()), vol_top=float(V[top & body].sum() / V[body].sum()),
                          axial_floor=float(axial[0] / axial.max()), axial_top=float(axial[-1] / axial.max()))
        # display: 2 x 2 volume-weighted rebinning (the bins near the axis are small and noisy)
        m2 = n // 2
        Fv = (F * V)[:2 * m2, :2 * m2].reshape(m2, 2, m2, 2).sum(axis=(1, 3))
        Vv = V[:2 * m2, :2 * m2].reshape(m2, 2, m2, 2).sum(axis=(1, 3))
        Bv = (V * body)[:2 * m2, :2 * m2].reshape(m2, 2, m2, 2).sum(axis=(1, 3))
        G = np.where(Bv > 0, Fv / np.maximum(Bv, 1e-30), 0.0)
        G /= G.max()
        cmap = LinearSegmentedColormap.from_list('th', ['#ffffff', '#cfe0f5', BLUE, '#123a6b'])
        ext = [0, rmax, zmin, zmax]
        im = ax.imshow(G, origin='lower', extent=ext, aspect='equal', cmap=cmap, vmin=0, vmax=1,
                       interpolation='bilinear')
        r2 = (np.arange(m2) + 0.5) * rmax / m2; z2 = zmin + (np.arange(m2) + 0.5) * (zmax - zmin) / m2
        ax.contour(r2, z2, G, levels=[0.2, 0.4, 0.6, 0.8], colors=INK, linewidths=0.4)
        cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03)
        cb.set_label('thermal flux (rel.)', fontsize=7)
        cb.ax.tick_params(labelsize=6.5)
    # outline of the graphite body (sphere r0 = 13 ft on the floor, cube, flattened top)
    z = np.linspace(ZBOT, ZBOT + 57 * H, 400)
    r0, zc = 396.24, ZBOT + 396.24
    rs = np.sqrt(np.maximum(r0 ** 2 - (z - zc) ** 2, 0))
    kz = ZBOT + np.array([41.0, 44.5, 51.0, 55.5]) * H; kr = np.array([12.1, 11.7, 9.3, 6.8]) * FT
    rc = np.interp(z, kz, kr, left=np.inf)
    hi = z > kz[-1]
    rc[hi] = kr[-1] + (z[hi] - kz[-1]) * (kr[-1] - kr[-2]) / (kz[-1] - kz[-2])
    rb = np.minimum(np.minimum(rs, rc), 368.30)
    ax.plot(rb, z, color=INK, lw=0.9)
    ax.plot([0, rb[-1]], [z[-1], z[-1]], color=INK, lw=0.9)
    ax.plot([0, rb[0]], [ZBOT, ZBOT], color=INK, lw=0.9)
    th = np.linspace(0, np.pi, 100)
    ax.plot(165 * np.sin(th), ZBOT + 309 + 165 * np.cos(th), color=AMBER, lw=1.0, ls='--')
    ax.text(8, ZBOT + 309 + 172, 'metal lumps', color='#7a5200', fontsize=6.5, va='bottom',
            bbox=dict(fc='white', ec='none', alpha=0.85, pad=0.4), zorder=6)
    ax.set_xlim(0, 400); ax.set_ylim(ZBOT - 5, ZBOT + 57 * H + 15)
    ax.set_xlabel(r'$\rho$ (cm)'); ax.set_ylabel('$z$ (cm)')
    ax.grid(False)
    # equal aspect makes this axes box shorter: put its letter on the same line as (a) and (b)
    from matplotlib.transforms import blended_transform_factory
    ax.text(-0.30, 1.02, '(c)', transform=blended_transform_factory(ax.transAxes, fig.axes[0].transAxes),
            fontsize=9, fontweight='bold', va='bottom', ha='left')
    style.save(fig, FIG / 'pile')
    (RUN / 'pile_results.json').write_text(json.dumps(res, indent=2))
    print(json.dumps({k: (v['crossing'] if isinstance(v, dict) and 'crossing' in v else v) for k, v in res.items()
                      if k != 'map'}, indent=1))


if __name__ == '__main__':
    main()
