"""Minimal, self-contained ENDF-6 reader (pure Python + numpy).

Only the record types needed for pointwise processing are implemented:
TEXT, CONT/HEAD, LIST, TAB1, TAB2.  Interpolation laws INT=1..5 are
supported for TAB1 evaluation and linearisation.

Reference: ENDF-6 Formats Manual, CSEWG Document ENDF-102 (BNL-203218-2018-INRE),
chapter 0 (record types) and chapter 1-3.
"""
import re
import numpy as np

_float_re = re.compile(r'([0-9.])([+-])(\d+)$')


def fnum(s):
    """Convert an 11-character ENDF field to float (handles 1.234567+5 forms)."""
    s = s.strip()
    if not s:
        return 0.0
    try:
        return float(s)
    except ValueError:
        pass
    s2 = s.replace(' ', '')
    # mantissa followed by signed exponent without 'E'
    m = _float_re.search(s2)
    if m:
        i = m.start(2)
        return float(s2[:i] + 'e' + s2[i:])
    raise ValueError(f"cannot parse ENDF number '{s}'")


def inum(s):
    s = s.strip()
    if not s:
        return 0
    return int(float(s)) if ('.' in s) else int(s)


class Section:
    """Sequential reader over the lines of one (MF,MT) section."""

    def __init__(self, lines):
        self.lines = lines
        self.pos = 0

    def _next(self):
        line = self.lines[self.pos]
        self.pos += 1
        return line

    def text(self):
        return self._next()[:66]

    def cont(self):
        line = self._next()
        return (fnum(line[0:11]), fnum(line[11:22]), inum(line[22:33]),
                inum(line[33:44]), inum(line[44:55]), inum(line[55:66]))

    def _numbers(self, n):
        vals = []
        while len(vals) < n:
            line = self._next()
            for k in range(6):
                if len(vals) >= n:
                    break
                vals.append(fnum(line[11 * k:11 * k + 11]))
        return vals

    def _ints(self, n):
        vals = []
        while len(vals) < n:
            line = self._next()
            for k in range(6):
                if len(vals) >= n:
                    break
                vals.append(inum(line[11 * k:11 * k + 11]))
        return vals

    def list(self):
        c1, c2, l1, l2, npl, n2 = self.cont()
        b = self._numbers(npl)
        return (c1, c2, l1, l2, npl, n2), np.array(b)

    def tab1(self):
        c1, c2, l1, l2, nr, npts = self.cont()
        ints = self._ints(2 * nr)
        nbt = ints[0::2]
        itp = ints[1::2]
        xy = self._numbers(2 * npts)
        x = np.array(xy[0::2])
        y = np.array(xy[1::2])
        return (c1, c2, l1, l2, nr, npts), Tab1(x, y, nbt, itp)

    def tab2(self):
        c1, c2, l1, l2, nr, nz = self.cont()
        ints = self._ints(2 * nr)
        return (c1, c2, l1, l2, nr, nz), (ints[0::2], ints[1::2])


class Tab1:
    """Tabulated function y(x) with ENDF interpolation regions."""

    def __init__(self, x, y, nbt, itp):
        self.x = np.asarray(x, float)
        self.y = np.asarray(y, float)
        self.nbt = list(nbt)
        self.itp = list(itp)

    def law_of_interval(self):
        """Interpolation law for each interval i (between point i and i+1)."""
        n = len(self.x)
        law = np.empty(max(n - 1, 0), dtype=int)
        start = 0
        for nb, it in zip(self.nbt, self.itp):
            # region covers points start..nb-1 (1-based nb) -> intervals start..nb-2
            law[start:nb - 1] = it
            start = nb - 1
        if start < n - 1:
            law[start:] = self.itp[-1]
        return law

    def __call__(self, xq):
        """Evaluate with the ENDF interpolation law; zero outside the table."""
        xq = np.atleast_1d(np.asarray(xq, float))
        x, y = self.x, self.y
        out = np.zeros_like(xq)
        if len(x) == 0:
            return out
        law = self.law_of_interval()
        inside = (xq >= x[0]) & (xq <= x[-1])
        xi = xq[inside]
        # interval index: for a discontinuity (repeated x) take the right-hand
        # interval at the exact abscissa (searchsorted 'right' - 1)
        idx = np.searchsorted(x, xi, side='right') - 1
        idx = np.clip(idx, 0, len(x) - 2) if len(x) > 1 else np.zeros_like(idx)
        if len(x) == 1:
            out[inside] = y[0]
            return out
        x0, x1 = x[idx], x[idx + 1]
        y0, y1 = y[idx], y[idx + 1]
        lw = law[idx]
        res = np.empty_like(xi)
        dx = x1 - x0
        with np.errstate(divide='ignore', invalid='ignore'):
            t = np.where(dx > 0, (xi - x0) / np.where(dx > 0, dx, 1.0), 0.0)
            # law 1 histogram
            m = lw == 1
            res[m] = y0[m]
            # law 2 lin-lin
            m = lw == 2
            res[m] = y0[m] + t[m] * (y1[m] - y0[m])
            # law 3 lin-log (y linear in ln x)
            m = lw == 3
            if m.any():
                tl = np.log(xi[m] / x0[m]) / np.log(x1[m] / x0[m])
                res[m] = y0[m] + tl * (y1[m] - y0[m])
            # law 4 log-lin (ln y linear in x)
            m = lw == 4
            if m.any():
                ok = (y0[m] > 0) & (y1[m] > 0)
                r = np.where(ok, y0[m] * np.exp(t[m] * np.log(np.where(ok, y1[m] / np.where(y0[m] > 0, y0[m], 1), 1.0))),
                             y0[m] + t[m] * (y1[m] - y0[m]))
                res[m] = r
            # law 5 log-log
            m = lw == 5
            if m.any():
                ok = (y0[m] > 0) & (y1[m] > 0) & (x0[m] > 0)
                tl = np.log(xi[m] / np.where(x0[m] > 0, x0[m], 1)) / np.log(np.where(x0[m] > 0, x1[m] / np.where(x0[m] > 0, x0[m], 1), 2.0))
                r = np.where(ok, y0[m] * np.exp(tl * np.log(np.where(ok, y1[m] / np.where(y0[m] > 0, y0[m], 1), 1.0))),
                             y0[m] + t[m] * (y1[m] - y0[m]))
                res[m] = r
            # zero-length interval (discontinuity): right value
            m = dx <= 0
            res[m] = y1[m]
        out[inside] = res
        return out

    def linearized(self, tol=1e-4, maxpass=40):
        """Return (x, y) on a grid on which lin-lin interpolation reproduces the
        table to relative accuracy tol (only non-linear intervals are refined)."""
        x = self.x.copy()
        y = self.y.copy()
        law = self.law_of_interval()
        if np.all(law == 2) or len(x) < 2:
            return x, y
        xs = [x]
        # refine each non-linear interval by recursive bisection
        new_x = []
        for i in np.nonzero(law != 2)[0]:
            a, b = x[i], x[i + 1]
            if b <= a:
                continue
            if law[i] == 1:
                # histogram: step at b -> put point just below b
                new_x.append(np.array([b * (1 - 1e-9)]))
                continue
            seg = np.array([a, b])
            for _ in range(maxpass):
                mid = 0.5 * (seg[:-1] + seg[1:])
                # use geometric midpoints for log-x laws
                if law[i] in (3, 5) and a > 0:
                    mid = np.sqrt(seg[:-1] * seg[1:])
                ye = self(mid)
                yl = self(seg[:-1]) + (mid - seg[:-1]) / (seg[1:] - seg[:-1]) * (self(seg[1:]) - self(seg[:-1]))
                bad = np.abs(ye - yl) > tol * np.abs(ye) + 1e-30
                if not bad.any():
                    break
                seg = np.sort(np.concatenate([seg, mid[bad]]))
            new_x.append(seg[1:-1])
        if new_x:
            xn = np.concatenate([x] + new_x)
            order = np.argsort(xn, kind='mergesort')
            xn = xn[order]
            yn = self(xn)
            # keep original y values at original points (discontinuities)
            return xn, yn
        return x, y


def read_endf(path, wanted_mf=None):
    """Return dict {(MF,MT): [lines]} for one-material ENDF tape."""
    secs = {}
    with open(path, 'r', errors='replace') as f:
        for line in f:
            line = line.rstrip('\n').ljust(80)
            try:
                mat = int(line[66:70])
                mf = int(line[70:72])
                mt = int(line[72:75])
            except ValueError:
                continue
            if mat <= 0 or mf == 0 or mt == 0:
                continue
            if wanted_mf is not None and mf not in wanted_mf:
                continue
            secs.setdefault((mf, mt), []).append(line)
    return secs


def header_info(secs):
    s = Section(secs[(1, 451)])
    za, awr, lrp, lfi, nlib, nmod = s.cont()
    elis, sta, lis, liso, _, nfor = s.cont()
    awi, emax, lrel, _, nsub, nver = s.cont()
    temp, _, ldrv, _, nwd, nxc = s.cont()
    text = [s.text() for _ in range(nwd)]
    mat = int(secs[(1, 451)][0][66:70])
    return dict(ZA=za, AWR=awr, LRP=lrp, LFI=lfi, NLIB=nlib, NMOD=nmod,
                EMAX=emax, NSUB=nsub, NVER=nver, TEMP=temp, text=text, MAT=mat)


def read_mf3(secs, mt):
    s = Section(secs[(3, mt)])
    za, awr, _, _, _, _ = s.cont()
    (qm, qi, _, lr, nr, npts), tab = s.tab1()
    return dict(QM=qm, QI=qi, LR=lr, tab=tab)
