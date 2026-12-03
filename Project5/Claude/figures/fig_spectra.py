"""Neutron spectra (flux per unit lethargy, per unit volume) in fuel and moderator:
CP-1 UO2 lattice (graphite, 20.955 cm) versus the hot PWR lattice (water, 1.26 cm).
Model B runs with Maxwellian thermal energies and corrected kinematics.
Writes figures/spectra.{pdf,png} and runs/keff/spectra.json.
"""
import sys, json, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import style
from style import BLUE, RED, GREEN, AMBER, MAGENTA, GREY, INK
import matplotlib.pyplot as plt
from fig_keff_cp1 import read_summary

ROOT = pathlib.Path(__file__).resolve().parent.parent
RUN = ROOT / 'runs' / 'keff'


def load(prefix):
    A = np.loadtxt(RUN / f'{prefix}_spectrum.txt', comments='#')
    s = read_summary(RUN / f'{prefix}_summary.txt')
    E = np.sqrt(A[:, 0] * A[:, 1]) * 1e6           # eV, bin centre
    vf, vm = s['vfuel_frac'], s['vmod_frac']
    phi_f, phi_m = A[:, 2] / vf, A[:, 5] / vm         # per unit volume (fraction of cell)
    return E, phi_f, phi_m, s


def rebin(E, y, k=4):
    n = len(E) // k * k
    return np.exp(np.log(E[:n]).reshape(-1, k).mean(1)), y[:n].reshape(-1, k).mean(1)


def main():
    style.setup()
    fig, ax = plt.subplots(figsize=(style.COL1, 2.55))
    out = {}
    for prefix, col, lab in [('B_cp1_tallies_uo2_maxwell', BLUE, 'CP-1'), ('B_lwr_tallies_hot_maxwell', RED, 'PWR')]:
        f = RUN / f'{prefix}_spectrum.txt'
        if not f.exists():
            continue
        E, pf, pm, s = load(prefix)
        norm = np.interp(1.0e3, E, pm)                 # moderator flux per lethargy at 1 keV = 1
        Er, pmr = rebin(E, pm / norm); _, pfr = rebin(E, pf / norm)
        ax.loglog(Er, pmr, color=col, lw=1.3, label=f'{lab}, moderator')
        ax.loglog(Er, pfr, color=col, lw=0.9, ls='--', label=f'{lab}, fuel')
        th = E < 0.625
        out[lab] = dict(thermal_peak_mod=float(pmr.max()), E_peak_mod=float(Er[np.argmax(pmr)]),
                        fuel_to_mod_thermal=float(np.sum(pf[th]) / np.sum(pm[th])),
                        frac_flux_thermal_mod=float(np.sum(pm[th]) / np.sum(pm)))
    ax.set_xlim(1e-3, 2e7); ax.set_ylim(3e-3, 300)
    ax.set_xlabel('neutron energy (eV)')
    ax.set_ylabel(r'$E\,\phi(E)$ per unit volume (rel.)')
    for e, t in [(6.67, '6.67'), (20.9, '20.9'), (36.7, '36.7')]:
        ax.annotate(t, xy=(e, 0.006), xytext=(e, 0.0042), fontsize=5.8, color=GREY, ha='center')
    ax.legend(loc='upper right', fontsize=6.3, ncol=1)
    style.save(fig, ROOT / 'figures' / 'spectra')
    (RUN / 'spectra.json').write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
