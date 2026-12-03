"""Exact free-gas (Solbrig) Doppler broadening of lin-lin data: SIGMA1 method.

  sigma_T(y) = 1/(y^2 sqrt(pi)) * Int_0^inf x^2 sigma_0(x) [exp(-(x-y)^2) - exp(-(x+y)^2)] dx
  x = sqrt(A E_rel / kT),  y = sqrt(A E / kT),  A = AWR (target/neutron mass)

Reference: D.E. Cullen and C.R. Weisbin, Nucl. Sci. Eng. 60, 199 (1976).
Between two 0 K grid points sigma is linear in E, i.e. sigma = s0 + s (x^2 - x_k^2);
expanding x^2 sigma(x) as a quartic in z = x -/+ y gives the integral exactly in
terms of the incomplete Gaussian moments
  G_n(t) = 1/sqrt(pi) Int_0^t z^n exp(-z^2) dz ,  n = 0..4.
The kernel is truncated at |x - y| <= WIN (exp(-WIN^2) ~ 2e-16 for WIN=6).
Below the lowest tabulated energy, capture/fission are extended as 1/v and
elastic as a constant (standard practice) down to 1e-5*EMIN.
"""
import numpy as np
from scipy.special import erf

from resonance import KB_EV

SQPI = np.sqrt(np.pi)
WIN = 6.0
HGL = 0.1                                   # narrow-interval threshold in x
GL_X, GL_W = np.polynomial.legendre.leggauss(4)


def _G(t):
    """Return array (5, n) of G_0..G_4 at t."""
    t2 = t * t
    ex = np.exp(-t2) / (2.0 * SQPI)
    G0 = 0.5 * erf(t)
    G1 = -np.expm1(-t2) / (2.0 * SQPI)
    G2 = 0.5 * G0 - t * ex
    G3 = G1 - t2 * ex
    G4 = 1.5 * G2 - t2 * t * ex
    return np.vstack([G0, G1, G2, G3, G4])


def extend_low(E, S, kind, n_ext=2000, fac=1e-5):
    """Prepend points below E[0] down to fac*E[0]; kind[r] = 'const' or '1/v'."""
    e0 = E[0]
    Ee = np.geomspace(e0 * fac, e0, n_ext + 1)[:-1]
    Se = np.empty((S.shape[0], n_ext))
    for r in range(S.shape[0]):
        if kind[r] == '1/v':
            Se[r] = S[r, 0] * np.sqrt(e0 / Ee)
        else:
            Se[r] = S[r, 0]
    return np.concatenate([Ee, E]), np.concatenate([Se, S], axis=1)


class Broadener:
    def __init__(self, E0, S0, awr, T, kinds=None, max_pairs=2_000_000):
        """E0: strictly increasing 0 K energies (eV); S0: (m, N) lin-lin xs."""
        self.awr = awr
        self.T = T
        self.kT = KB_EV * T
        m = S0.shape[0]
        if kinds is None:
            kinds = ['const'] + ['1/v'] * (m - 1)
        E, S = extend_low(np.asarray(E0, float), np.asarray(S0, float), kinds)
        self.E = E
        self.S = S
        self.x = np.sqrt(awr * E / self.kT)
        x2 = self.x * self.x
        # per-interval slope in x^2
        dx2 = np.diff(x2)
        self.slope = np.diff(S, axis=1) / dx2[None, :]
        self.max_pairs = max_pairs

    def __call__(self, Eout):
        Eout = np.atleast_1d(np.asarray(Eout, float))
        y = np.sqrt(self.awr * Eout / self.kT)
        out = np.zeros((self.S.shape[0], len(Eout)))
        out += self._term(y, +1)
        small = y < WIN
        if small.any():
            out[:, small] -= self._term(y[small], -1)
        # beyond the tabulated range (top end) keep 0 K value
        return out

    def _term(self, y, sgn):
        """sgn=+1: exp(-(x-y)^2) part; sgn=-1: exp(-(x+y)^2) part."""
        x = self.x
        N = len(x)
        if sgn > 0:
            lo = np.searchsorted(x, y - WIN, side='right') - 1
            hi = np.searchsorted(x, y + WIN, side='left')
        else:
            lo = np.zeros(len(y), int)
            hi = np.searchsorted(x, WIN - y, side='left')
        lo = np.clip(lo, 0, N - 2)
        hi = np.clip(hi, 1, N - 1)
        hi = np.maximum(hi, lo + 1)
        nint = hi - lo                    # intervals per output energy
        res = np.zeros((self.S.shape[0], len(y)))
        # chunk output energies so that the number of (interval) pairs is bounded
        cum = np.cumsum(nint)
        start = 0
        while start < len(y):
            base = cum[start - 1] if start > 0 else 0
            stop = int(np.searchsorted(cum, base + self.max_pairs, side='right'))
            stop = max(stop, start + 1)
            sl = slice(start, stop)
            res[:, sl] = self._chunk(y[sl], lo[sl], hi[sl], sgn)
            start = stop
        return res

    def _chunk(self, y, lo, hi, sgn):
        """Sum the kernel integrals over intervals k = lo..hi-1 for each y.

        Narrow intervals (dx < HGL) are integrated with 4-point Gauss-Legendre
        applied to the exact lin-lin integrand (robust for steep 1/v-like
        segments, where the moment expansion would cancel catastrophically);
        wider intervals use the analytic SIGMA1 moment formulas."""
        x = self.x
        nint = hi - lo
        tot = int(nint.sum())
        owner = np.repeat(np.arange(len(y)), nint)
        first = np.repeat(np.cumsum(nint) - nint, nint)
        k = lo[owner] + (np.arange(tot) - first)
        yk = y[owner]
        xa = x[k]
        xb = x[k + 1]
        h = xb - xa
        out = np.zeros((self.S.shape[0], len(y)))
        narrow = h < HGL
        # ---- Gauss-Legendre part
        iN = np.nonzero(narrow)[0]
        if len(iN):
            xaN, xbN, hN, yN = xa[iN], xb[iN], h[iN], yk[iN]
            kN = k[iN]
            den = (xbN - xaN) * (xbN + xaN)
            acc = np.zeros((self.S.shape[0], len(iN)))
            for xi, wi in zip(GL_X, GL_W):
                xq = 0.5 * (xaN + xbN) + 0.5 * hN * xi
                fq = (xq - xaN) * (xq + xaN) / den          # fraction of the E-interval
                arg = xq - yN if sgn > 0 else xq + yN
                kern = wi * 0.5 * hN * xq * xq * np.exp(-arg * arg)
                for r in range(self.S.shape[0]):
                    sa = self.S[r, kN]
                    sq = sa + fq * (self.S[r, kN + 1] - sa)
                    acc[r] += kern * sq
            ownN = owner[iN]
            inv = 1.0 / (SQPI * y * y)
            for r in range(self.S.shape[0]):
                out[r] += np.bincount(ownN, weights=acc[r], minlength=len(y)) * inv
        # ---- analytic part for wide intervals
        iW = np.nonzero(~narrow)[0]
        if len(iW):
            kW = k[iW]
            yW = yk[iW]
            xaW, xbW = xa[iW], xb[iW]
            if sgn > 0:
                Ga, Gb = _G(xaW - yW), _G(xbW - yW)
            else:
                Ga, Gb = _G(xaW + yW), _G(xbW + yW)
            H = Gb - Ga
            inv_y = 1.0 / yW
            inv_y2 = inv_y * inv_y
            dyx = (yW - xaW) * (yW + xaW)
            ownW = owner[iW]
            for r in range(self.S.shape[0]):
                sl = self.slope[r, kW]
                c0 = self.S[r, kW] + sl * dyx
                ys = yW * sl
                if sgn > 0:
                    val = (c0 * H[0] + 2.0 * (ys + c0 * inv_y) * H[1] + (5.0 * sl + c0 * inv_y2) * H[2]
                           + 4.0 * sl * inv_y * H[3] + sl * inv_y2 * H[4])
                else:
                    val = (c0 * H[0] - 2.0 * (ys + c0 * inv_y) * H[1] + (5.0 * sl + c0 * inv_y2) * H[2]
                           - 4.0 * sl * inv_y * H[3] + sl * inv_y2 * H[4])
                out[r] += np.bincount(ownW, weights=val, minlength=len(y))
        return out


def freegas_constant(sig, awr, T, E):
    """Analytic free-gas broadening of an energy-independent cross section."""
    y = np.sqrt(awr * E / (KB_EV * T))
    return sig * ((1.0 + 0.5 / y ** 2) * erf(y) + np.exp(-y * y) / (y * SQPI))
