#!/usr/bin/env python3
"""0 K point values of the ENDF/B-VIII.0 cross sections at E = 0.0253 eV (2200 m/s).

For every ENDF-6 file given on the command line this prints elastic (MT2), capture
(MT102) and fission (MT18) at 0.0253 eV, reconstructed at 0 K from the resolved-
resonance parameters (MF2) plus the MF3 background (reconstruct.Nuclide), together
with nu-bar total (MF1/MT452) at 0.0253 eV and at 2 MeV when present.

The ENDF files are untrusted *data*: they are only parsed, never executed.
Usage:  python -I thermal_endf8.py <file.endf> [more files]
Used for Claude/research/moderator_constants.{json,md} (cross-checks against the
published ENDF/B-VIII.0 / VIII.1 thermal values of Brown 2018 and Pritychenko 2025).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from reconstruct import Nuclide  # noqa: E402

E_TH = 0.0253   # eV


def main(paths):
    print(f"{'file':24s} {'AWR':>9s} {'el(b)':>10s} {'cap(b)':>11s} {'fis(b)':>10s} "
          f"{'nu(0.0253)':>10s} {'nu(2MeV)':>9s}")
    for p in paths:
        nuc = Nuclide(p, os.path.basename(p))
        el, cap, fis = nuc.eval_partials(np.array([E_TH]))[:, 0]
        nu_th = nu_2 = float('nan')
        nb = nuc.nubar(452)
        if nb is not None:
            E, nu, _ = nb
            nu_th = float(np.interp(E_TH, E, nu))
            nu_2 = float(np.interp(2e6, E, nu))
        print(f"{os.path.basename(p):24s} {nuc.AWR:9.4f} {el:10.4f} {cap:11.5g} {fis:10.4g} "
              f"{nu_th:10.4f} {nu_2:9.4f}")


if __name__ == "__main__":
    main(sys.argv[1:])
