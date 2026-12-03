"""0 K pointwise reconstruction of ENDF-6 neutron data.

* MF3 tables are linearised (INT=1..5 -> lin-lin) and discontinuities
  (repeated energies) are nudged by +1e-9 relative so grids are strictly
  ascending.
* In the resolved resonance region (RRR) the resonance cross sections
  (resonance.py) are added to the MF3 backgrounds (MT2, MT18, MT102) on an
  adaptively refined grid (recursive bisection until lin-lin interpolation
  reproduces elastic, capture and fission at every interval midpoint within
  rtol (relative) or atol_frac * total (absolute)).
* Unresolved range: all evaluations used here have LSSF=1, i.e. MF3 already
  contains the infinitely-dilute average cross sections; they are used as is.
* "other" = sum of all non-redundant partial reactions except MT2, MT18
  (and its partials), MT102.
"""
import numpy as np

from endf import read_endf, header_info, read_mf3, Section
from resonance import read_mf2, ResolvedRange

NUDGE = 1e-9
EMIN = 1e-5          # eV
EMAX = 2e7           # eV


def strictly_increasing(x, y):
    """Nudge repeated abscissae (discontinuities) up by NUDGE relative."""
    x = np.array(x, float)
    y = np.array(y, float)
    for i in range(1, len(x)):
        if x[i] <= x[i - 1]:
            x[i] = x[i - 1] * (1.0 + NUDGE)
    return x, y


class LinTable:
    """Lin-lin table with strictly increasing x; zero outside unless extrap."""

    def __init__(self, x, y):
        self.x, self.y = strictly_increasing(x, y)

    def __call__(self, e, right=0.0):
        return np.interp(e, self.x, self.y, left=0.0, right=right)


def linearize_tab1(tab, tol=1e-5):
    x, y = tab.linearized(tol=tol)
    return LinTable(x, y)


# MT bookkeeping ------------------------------------------------------------
REDUNDANT = {1, 3, 10, 18, 19, 20, 21, 38, 27, 101, 120, 151}
NEUTRON_OUT = {11, 16, 17, 22, 23, 24, 25, 28, 29, 30, 32, 33, 34, 35, 36, 37,
               41, 42, 44, 45} | set(range(152, 201))


def other_mts(mts):
    """Non-overlapping set of MTs making up 'other' (all except 2, fission, 102)."""
    mts = set(mts)
    use = set()
    inel = {4} if 4 in mts else {m for m in mts if 50 <= m <= 91}
    use |= inel
    nout = {m for m in mts if m in NEUTRON_OUT}
    if 16 not in mts:
        nout |= {m for m in mts if 875 <= m <= 891}
    use |= nout
    absn = set()
    if 5 in mts:
        absn.add(5)
    for summt, lo, hi in [(103, 600, 649), (104, 650, 699), (105, 700, 749),
                          (106, 750, 799), (107, 800, 849)]:
        if summt in mts:
            absn.add(summt)
        else:
            absn |= {m for m in mts if lo <= m <= hi}
    absn |= {m for m in mts if m in (108, 109, 111, 112, 113, 114, 115, 116, 117)}
    use |= absn
    return sorted(use), sorted(inel), sorted(nout), sorted(absn)


class Nuclide:
    def __init__(self, path, name):
        self.name = name
        self.path = path
        secs = read_endf(path, wanted_mf={1, 2, 3, 5, 6})
        self.secs = secs
        self.hdr = header_info(secs)
        self.AWR = self.hdr['AWR']
        self.MAT = self.hdr['MAT']
        self.mf2 = read_mf2(secs)
        self.mf3raw = {k[1]: read_mf3(secs, k[1]) for k in secs if k[0] == 3}
        self.mf3 = {mt: linearize_tab1(d['tab']) for mt, d in self.mf3raw.items()}
        self.other, self.inel_mts, self.nout_mts, self.abs_mts = other_mts(self.mf3.keys())
        self.rranges = []
        self.urr = []
        for iso in self.mf2['isotopes']:
            for rr in iso['ranges']:
                if rr['LRU'] == 1:
                    self.rranges.append(ResolvedRange(rr))
                elif rr['LRU'] == 2:
                    self.urr.append(rr)
                    if rr.get('LSSF', 1) != 1:
                        raise NotImplementedError("LSSF=0 unresolved range")

    # ------------------------------------------------------------------
    def mf3_val(self, mt, E):
        """Lin-lin MF3 value; zero below the table, constant above its last point."""
        if mt not in self.mf3:
            return np.zeros_like(E)
        t = self.mf3[mt]
        return t(E, right=t.y[-1])

    def other_val(self, E, which=None):
        mts = self.other if which is None else which
        out = np.zeros_like(E)
        for mt in mts:
            out += self.mf3_val(mt, E)
        return out

    def background(self, E):
        """el, cap, fis MF3 values (backgrounds inside the RRR)."""
        return self.mf3_val(2, E), self.mf3_val(102, E), self.mf3_val(18, E)

    def mf3_grid(self, emax):
        pts = [EMIN, EMAX]
        for mt in set(self.other) | {2, 18, 102}:
            if mt in self.mf3:
                x = self.mf3[mt].x
                pts.append(x[(x >= EMIN) & (x <= emax)])
        g = np.unique(np.concatenate([np.atleast_1d(p) for p in pts]))
        return g

    def thresholds(self):
        th = []
        for mt in self.other:
            t = self.mf3[mt]
            nz = np.nonzero(t.y > 0)[0]
            if len(nz) and nz[0] > 0:
                th.append(t.x[nz[0] - 1])
            th.append(t.x[0])
        return np.unique(np.array(th)) if th else np.zeros(0)

    # ------------------------------------------------------------------
    nproc = 1

    def eval_partials(self, E):
        """el, cap, fis at 0 K (resonance + background) at arbitrary E (parallel)."""
        from par import pmap
        E = np.asarray(E, float)
        if self.nproc > 1 and len(E) > 4000 and self.rranges:
            return pmap(self._eval_serial, E, nproc=self.nproc, chunk=2000)
        return self._eval_serial(E)

    def _eval_serial(self, E):
        el, cap, fis = self.background(E)
        for rr in self.rranges:
            st, sn, sg, sf = rr.evaluate(E)
            el = el + sn
            cap = cap + sg
            fis = fis + sf
        return np.vstack([el, cap, fis])

    def reconstruct(self, rtol=2e-4, atol_frac=1e-7, emax=EMAX * 1.05, log=print,
                    max_pass=60):
        """Return dict with E (eV) and el, cap, fis, other arrays at 0 K."""
        grid = [self.mf3_grid(emax)]
        disc = []
        for rr in self.rranges:
            lo, hi = rr.EL, rr.EH
            ng = int(np.ceil(np.log10(hi / lo) * 40)) + 1
            grid.append(np.geomspace(lo, hi, ng))
            grid.append(rr.node_energies())
            # discontinuity at the upper boundary: left value at EH, right at EH(1+nudge)
            grid.append(np.array([hi, hi * (1 + NUDGE)]))
            disc.append(hi)
            if lo > EMIN:
                grid.append(np.array([lo * (1 - NUDGE), lo]))
                disc.append(lo * (1 - NUDGE))
        E = np.unique(np.concatenate(grid))
        E = E[(E >= EMIN) & (E <= emax)]
        S = self.eval_partials(E)
        # adaptive refinement only where resonance contributions exist
        in_rrr = np.zeros(len(E) - 1, bool)
        for rr in self.rranges:
            in_rrr |= (E[:-1] >= rr.EL) & (E[1:] <= rr.EH)
        conv = ~in_rrr
        npass = 0
        while True:
            idx = np.nonzero(~conv)[0]
            if len(idx) == 0 or npass >= max_pass:
                break
            npass += 1
            a, b = E[idx], E[idx + 1]
            tiny = (b - a) <= 1e-8 * a      # never split below 1e-8 relative (protects nudged discontinuities)
            Em = 0.5 * (a + b)
            Sm = self.eval_partials(Em)
            lin = 0.5 * (S[:, idx] + S[:, idx + 1])
            tot = Sm.sum(axis=0)
            err = np.abs(Sm - lin)
            bad = np.any(err > rtol * np.abs(Sm) + atol_frac * np.abs(tot) + 1e-12, axis=0) & ~tiny
            # insert midpoints of bad intervals
            newE = Em[bad]
            newS = Sm[:, bad]
            allE = np.concatenate([E, newE])
            allS = np.concatenate([S, newS], axis=1)
            is_old = np.concatenate([np.ones(len(E), bool), np.zeros(len(newE), bool)])
            order = np.argsort(allE, kind='mergesort')
            E, S, is_old = allE[order], allS[:, order], is_old[order]
            conv = is_old[:-1] & is_old[1:]
            # intervals outside the RRR are always converged
            in_rrr = np.zeros(len(E) - 1, bool)
            for rr in self.rranges:
                in_rrr |= (E[:-1] >= rr.EL) & (E[1:] <= rr.EH)
            conv |= ~in_rrr
            log(f"  [{self.name}] pass {npass}: tested {len(idx)} intervals, refined {bad.sum()}, N={len(E)}")
        oth = self.other_val(E)
        return dict(E=E, el=S[0], cap=S[1], fis=S[2], other=oth, disc=np.array(disc),
                    npass=npass)

    def verify(self, rec, frac=(0.25, 0.75), rtol=2e-4, atol_frac=1e-7):
        """Check lin-lin interpolation of the 0 K grid at interior points of each
        RRR interval. Returns max relative error (where above the abs floor)."""
        E = rec['E']
        S = np.vstack([rec['el'], rec['cap'], rec['fis']])
        res = {}
        for rr in self.rranges:
            m = (E[:-1] >= rr.EL) & (E[1:] <= rr.EH)
            idx = np.nonzero(m)[0]
            worst = 0.0
            nfail = 0
            for f in frac:
                Eq = E[idx] + f * (E[idx + 1] - E[idx])
                Sq = self.eval_partials(Eq)
                lin = S[:, idx] + f * (S[:, idx + 1] - S[:, idx])
                tot = Sq.sum(axis=0)
                err = np.abs(Sq - lin)
                floor = atol_frac * tot + 1e-12
                rel = np.where(err > floor, err / np.maximum(np.abs(Sq), 1e-300), 0.0)
                worst = max(worst, rel.max())
                nfail += int(np.sum(np.any(err > 1e-3 * np.abs(Sq) + floor, axis=0)))
            res[(rr.EL, rr.EH)] = (worst, nfail, len(idx))
        return res

    # ------------------------------------------------------------------
    def nubar(self, mt=452):
        if (1, mt) not in self.secs:
            return None
        s = Section(self.secs[(1, mt)])
        za, awr, ldg, lnu, _, _ = s.cont()
        if mt == 455:
            if ldg == 0:
                s.list()
            else:
                raise NotImplementedError
        if lnu == 1:
            _, c = s.list()
            E = np.geomspace(EMIN, EMAX, 400)
            nu = np.polyval(c[::-1], E)
            return E, nu, 'polynomial (LNU=1)'
        (_, _, _, _, nr, npts), tab = s.tab1()
        x, y = tab.linearized(tol=1e-5)
        x, y = strictly_increasing(x, y)
        keep = (x >= EMIN) & (x <= EMAX)
        xe = np.concatenate([x[keep], [EMAX]]) if x[keep][-1] < EMAX else x[keep]
        ye = np.interp(xe, x, y)
        if xe[0] > EMIN:
            xe = np.concatenate([[EMIN], xe])
            ye = np.concatenate([[np.interp(EMIN, x, y)], ye])
        return xe, ye, f'tabulated (LNU=2), INT={list(zip(tab.nbt, tab.itp))}'

    def mf6_mean_energy(self, mt=91):
        """Mean outgoing-neutron energy vs incident energy from MF6 LAW=1.

        Returns (E_in, <E'>_lab, <E'>_cm, description) in eV.  For LCT=2 (CM)
        <E'_lab> = <E'_cm> + E/(A+1)^2 + 2 sqrt(E)/(A+1) * Int sqrt(E') f1(E') dE' / Int f0 dE'
        (exact two-body CM->lab relation; f1 = first Legendre coefficient, LANG=1,
        which is not normalised: <mu_cm>(E') = f1/f0, ENDF-102 Eq. 6.3)."""
        if (6, mt) not in self.secs:
            raise NotImplementedError("no MF6 data")
        s = Section(self.secs[(6, mt)])
        za, awr, jp, lct, nk, _ = s.cont()
        for k in range(nk):
            (zap, awp, lip, law, nr, np_), ytab = s.tab1()
            if law != 1:
                raise NotImplementedError(f"MF6 LAW={law}")
            (_, _, lang, lep, nr2, ne), interp = s.tab2()
            Ein, Elab, Ecm = [], [], []
            for ie in range(ne):
                (_, e, nd, na, nw, nep), b = s.list()
                if zap != 1.0:
                    continue
                b = b.reshape(nep, na + 2)
                ep, f0 = b[:, 0], b[:, 1]
                f1 = b[:, 2] if (na >= 1 and lang == 1) else np.zeros(nep)
                h = np.diff(ep)
                if lep == 1:          # histogram in E'
                    norm = np.sum(f0[:-1] * h)
                    m1 = np.sum(f0[:-1] * 0.5 * (ep[1:] ** 2 - ep[:-1] ** 2))
                    c1 = np.sum(f1[:-1] * (2.0 / 3.0) * (ep[1:] ** 1.5 - ep[:-1] ** 1.5))
                else:                 # lin-lin in E' (exact moments of a linear f0)
                    norm = np.sum(0.5 * h * (f0[:-1] + f0[1:]))
                    m1 = np.sum(h * (ep[:-1] * (2 * f0[:-1] + f0[1:]) + ep[1:] * (f0[:-1] + 2 * f0[1:])) / 6.0)
                    sq = np.sqrt(ep)
                    c1 = np.sum(0.5 * h * (sq[:-1] * f1[:-1] + sq[1:] * f1[1:]))
                m_cm = m1 / norm if norm > 0 else 0.0
                if lct == 2:
                    A = awr
                    m_lab = m_cm + e / (A + 1) ** 2 + (2.0 * np.sqrt(e) / (A + 1)) * (c1 / norm if norm > 0 else 0.0)
                else:
                    m_lab = m_cm
                Ein.append(e)
                Elab.append(m_lab)
                Ecm.append(m_cm)
            if zap == 1.0:
                return (np.array(Ein), np.array(Elab), np.array(Ecm),
                        f'MF6/MT{mt} LAW=1 LANG={lang} LEP={lep} LCT={lct}')
        raise NotImplementedError("no MF6 neutron product for MT")
