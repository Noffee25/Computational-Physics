"""Resolved-resonance cross sections from ENDF-6 MF2/MT151 parameters.

Implements (vectorised over energy, 0 K):
  * Reich-Moore, LRF=3 (ENDF-102 Appendix D.1.3, Eqs. D.27-D.33), with up to
    two fission channels, eliminated capture channel, channel-spin bookkeeping
    via the sign of AJ, and hard-sphere scattering for every (l,s,J) spin
    group that has no resonances.
  * Multi-level Breit-Wigner, LRF=2 (Eqs. D.1-D.21): multilevel elastic,
    single-level capture/fission, level-shift for l>0.

Conventions follow NJOY2016 reconr (csrmat/csmlbw/rdf2bw):
  channel radius  a = 0.123*(m_n*AWRI)^(1/3) + 0.08   (10^-12 cm) if NAPS=0,
  a = AP (or APL) if NAPS=1; phase-shift radius = APL if APL != 0 else AP.
Energies in eV, cross sections in barns (radii in 10^-12 cm -> pi/k^2 in b).
"""
import numpy as np

from endf import Section

# CODATA-2018 constants as tabulated in ENDF-102 (2023) Appendix H
AMU_EV = 931.49410242e6          # eV/c^2
MN_AMU = 1.00866491595           # neutron mass (u)
HBARC_EV_1E12CM = 197.3269804e6 * 1e-13 / 1e-12   # hbar*c in eV * (1e-12 cm)
CWAVEN = np.sqrt(2.0 * MN_AMU * AMU_EV) / HBARC_EV_1E12CM  # k = CWAVEN*sqrt(E[eV]) (1e-12 cm)^-1
KB_EV = 8.617333262e-5           # Boltzmann constant eV/K


def pen_shift(l, rho):
    """Hard-sphere penetrability P_l and shift factor S_l (ENDF-102 D.11-D.12)."""
    r2 = rho * rho
    if l == 0:
        return rho, np.zeros_like(rho)
    if l == 1:
        d = 1.0 + r2
        return rho * r2 / d, -1.0 / d
    if l == 2:
        d = 9.0 + 3.0 * r2 + r2 * r2
        return rho * r2 * r2 / d, -(18.0 + 3.0 * r2) / d
    if l == 3:
        d = 225.0 + 45.0 * r2 + 6.0 * r2 * r2 + r2 ** 3
        return rho * r2 ** 3 / d, -(675.0 + 90.0 * r2 + 6.0 * r2 * r2) / d
    raise ValueError("l > 3 not implemented")


def phase(l, rho):
    """Hard-sphere phase shift phi_l (ENDF-102 D.13), small-rho series for l=1."""
    rho = np.asarray(rho, float)
    if l == 0:
        return rho.copy()
    if l == 1:
        out = rho - np.arctan(rho)
        sm = rho < 1e-2
        r = rho[sm]
        out[sm] = r ** 3 / 3 - r ** 5 / 5 + r ** 7 / 7 - r ** 9 / 9
        return out
    if l == 2:
        return rho - np.arctan2(3.0 * rho, 3.0 - rho * rho)
    if l == 3:
        return rho - np.arctan2(rho * (15.0 - rho * rho), 15.0 - 6.0 * rho * rho)
    raise ValueError("l > 3 not implemented")


def read_mf2(secs):
    """Parse MF2/MT151 into a list of isotopes, each with a list of ranges."""
    s = Section(secs[(2, 151)])
    za, awr, _, _, nis, _ = s.cont()
    isotopes = []
    for _ in range(nis):
        zai, abn, _, lfw, ner, _ = s.cont()
        ranges = []
        for _ in range(ner):
            el, eh, lru, lrf, nro, naps = s.cont()
            rr = dict(EL=el, EH=eh, LRU=lru, LRF=lrf, NRO=nro, NAPS=naps)
            if nro != 0:
                _, rr['APtab'] = s.tab1()
            if lru == 0:
                spi, ap, _, _, _, _ = s.cont()
                rr.update(SPI=spi, AP=ap)
            elif lru == 1 and lrf in (1, 2, 3):
                spi, ap, lad, _, nls, nlsc = s.cont()
                rr.update(SPI=spi, AP=ap, NLS=nls, NLSC=nlsc, LAD=lad)
                lgroups = []
                for _ in range(nls):
                    (awri, apl_or_qx, l, lrx, n6, nrs), b = s.list()
                    b = b.reshape(nrs, 6) if nrs > 0 else np.zeros((0, 6))
                    lgroups.append(dict(AWRI=awri, X=apl_or_qx, L=l, LRX=lrx, par=b))
                rr['lgroups'] = lgroups
            elif lru == 2:
                # unresolved: only record LSSF (we require LSSF=1, i.e. MF3 holds
                # the infinitely-dilute cross sections); skip the parameters.
                if lfw == 0 and lrf == 1:
                    spi, ap, lssf, _, nls, _ = s.cont()
                    for _ in range(nls):
                        s.list()
                elif lfw == 1 and lrf == 1:
                    spi, ap, lssf, _, ne, nls = s.cont()
                    s.list()
                    for _ in range(nls):
                        _, _, _, _, njs, _ = s.cont()
                        for _ in range(njs):
                            s.list()
                elif lrf == 2:
                    spi, ap, lssf, _, nls, _ = s.cont()
                    for _ in range(nls):
                        _, _, _, _, njs, _ = s.cont()
                        for _ in range(njs):
                            s.list()
                else:
                    raise NotImplementedError("URR format")
                rr.update(SPI=spi, AP=ap, LSSF=lssf)
            else:
                raise NotImplementedError(f"LRU={lru} LRF={lrf}")
            ranges.append(rr)
        isotopes.append(dict(ZAI=zai, ABN=abn, LFW=lfw, ranges=ranges))
    return dict(ZA=za, AWR=awr, isotopes=isotopes)


class ResolvedRange:
    """Pre-processed resolved range, able to evaluate (el, cap, fis) at 0 K."""

    def __init__(self, rr):
        self.rr = rr
        self.EL, self.EH = rr['EL'], rr['EH']
        self.LRF = rr['LRF']
        self.NAPS = rr['NAPS']
        if rr['NRO'] != 0:
            raise NotImplementedError("energy-dependent AP in the resolved range")
        self.SPI = rr['SPI']
        self.AP = rr['AP']
        self.groups = []      # spin groups (RM) or l-groups (MLBW)
        self.missing = []     # (l, g_missing, phase_radius) for hard-sphere terms
        lg0 = rr['lgroups'][0]
        self.AWRI = lg0['AWRI']
        if self.LRF == 3:
            self._setup_rm()
        elif self.LRF in (1, 2):
            self._setup_mlbw()
        else:
            raise NotImplementedError

    # ------------------------------------------------------------------ RM
    def _radii(self, awri, apl):
        a_formula = 0.123 * (MN_AMU * awri) ** (1.0 / 3.0) + 0.08
        ra = a_formula
        if self.NAPS == 1:
            ra = self.AP
        aphase = self.AP
        if apl != 0.0:
            aphase = apl
            if self.NAPS == 1:
                ra = apl
        return ra, aphase

    def _setup_rm(self):
        I = self.SPI
        gden = 2.0 * (2.0 * I + 1.0)
        for lg in self.rr['lgroups']:
            l = lg['L']
            par = lg['par']
            awri = lg['AWRI']
            ra, aph = self._radii(awri, lg['X'])
            svals = [abs(I - 0.5) + k for k in range(int(round(I + 0.5 - abs(I - 0.5))) + 1)]
            # all (s,J) combinations
            combos = []
            for s_ in svals:
                Jmin = abs(l - s_)
                nJ = int(round(l + s_ - Jmin)) + 1
                for k in range(nJ):
                    combos.append((s_, Jmin + k))
            Js = sorted(set(round(J * 2) / 2 for _, J in combos))
            aj = par[:, 1]
            for J in Js:
                ss = [s_ for s_, JJ in combos if abs(JJ - J) < 1e-6]
                g = (2 * J + 1) / gden
                sel = np.abs(np.abs(aj) - J) < 0.25
                if len(ss) == 1:
                    subsets = [(ss[0], sel)]
                else:
                    slo, shi = min(ss), max(ss)
                    subsets = [(slo, sel & (aj < 0)), (shi, sel & (aj >= 0))]
                for s_, m in subsets:
                    if m.sum() == 0:
                        self.missing.append((l, g, aph, awri))
                        continue
                    p = par[m]
                    Er, GN, GG, GFA, GFB = p[:, 0], p[:, 2], p[:, 3], p[:, 4], p[:, 5]
                    kr = CWAVEN * awri / (awri + 1.0) * np.sqrt(np.abs(Er))
                    Pr, _ = pen_shift(l, kr * ra)
                    grp = dict(l=l, J=J, s=s_, g=g, ra=ra, aph=aph, awri=awri,
                               Er=Er, GG=GG,
                               bn=np.sqrt(GN / Pr),            # sqrt(GN/P(|Er|)); times sqrt(P(E))
                               af1=np.sign(GFA) * np.sqrt(np.abs(GFA)),
                               af2=np.sign(GFB) * np.sqrt(np.abs(GFB)),
                               fiss=bool(np.any(GFA != 0) or np.any(GFB != 0)),
                               fidx=np.nonzero((GFA != 0) | (GFB != 0))[0],
                               nres=int(m.sum()))
                    self.groups.append(grp)

    def _rm_eval(self, E):
        awri = self.AWRI
        k = CWAVEN * awri / (awri + 1.0) * np.sqrt(E)
        pifac = np.pi / (k * k)
        st = np.zeros_like(E)
        sn = np.zeros_like(E)
        sf = np.zeros_like(E)
        sa = np.zeros_like(E)
        for grp in self.groups:
            l, g = grp['l'], grp['g']
            kk = CWAVEN * grp['awri'] / (grp['awri'] + 1.0) * np.sqrt(E)
            P, _ = pen_shift(l, kk * grp['ra'])
            phi = phase(l, kk * grp['aph'])
            sqP = np.sqrt(P)
            # pole terms 1/(Er - E - i GG/2)
            Er, GG = grp['Er'], grp['GG']
            d = 1.0 / (Er[None, :] - E[:, None] - 0.5j * GG[None, :])
            bn = grp['bn']
            Knn = 0.5j * (d @ (bn * bn)) * P
            if not grp['fiss']:
                rho_nn = -Knn / (1.0 - Knn)
                rnf2 = 0.0
            else:
                fi = grp['fidx']          # only resonances with fission amplitudes
                af1, af2 = grp['af1'][fi], grp['af2'][fi]
                df = d[:, fi] if len(fi) < len(Er) else d
                bnf = bn[fi]
                Kn1 = 0.5j * (df @ (bnf * af1)) * sqP
                Kn2 = 0.5j * (df @ (bnf * af2)) * sqP
                K11 = 0.5j * (df @ (af1 * af1))
                K12 = 0.5j * (df @ (af1 * af2))
                K22 = 0.5j * (df @ (af2 * af2))
                n = len(E)
                Km = np.empty((n, 3, 3), complex)
                Km[:, 0, 0] = Knn; Km[:, 0, 1] = Kn1; Km[:, 0, 2] = Kn2
                Km[:, 1, 0] = Kn1; Km[:, 1, 1] = K11; Km[:, 1, 2] = K12
                Km[:, 2, 0] = Kn2; Km[:, 2, 1] = K12; Km[:, 2, 2] = K22
                M = np.eye(3)[None, :, :] - Km
                X = np.linalg.solve(M, Km)       # (I-K)^-1 K = (I-K)^-1 - I
                rho_nn = -X[:, 0, 0]
                rnf2 = np.abs(X[:, 0, 1]) ** 2 + np.abs(X[:, 0, 2]) ** 2
            e2 = np.exp(-2j * phi)
            sin2 = np.sin(phi) ** 2
            re_re2 = np.real(rho_nn * e2)
            # ENDF-102 Eqs. D.30-D.33 (all multiplied by pi/k^2 at the end)
            st += g * (4.0 * sin2 + 4.0 * re_re2)
            sn += g * (4.0 * sin2 + 4.0 * re_re2 - 4.0 * np.real(rho_nn) + 4.0 * np.abs(rho_nn) ** 2)
            sa += 4.0 * g * (np.real(rho_nn) - np.abs(rho_nn) ** 2)
            sf += 4.0 * g * rnf2
        for (l, g, aph, awri_m) in self.missing:
            kk = CWAVEN * awri_m / (awri_m + 1.0) * np.sqrt(E)
            phi = phase(l, kk * aph)
            add = 4.0 * g * np.sin(phi) ** 2
            st += add
            sn += add
        st *= pifac
        sn *= pifac
        sa *= pifac
        sf *= pifac
        cap = sa - sf
        return st, sn, cap, sf

    # ---------------------------------------------------------------- MLBW
    def _setup_mlbw(self):
        I = self.SPI
        den = 4.0 * I + 2.0
        for lg in self.rr['lgroups']:
            l = lg['L']
            par = lg['par']
            awri = lg['AWRI']
            if lg['LRX'] != 0:
                raise NotImplementedError("competitive width (LRX=1)")
            ra = 0.123 * (MN_AMU * awri) ** (1.0 / 3.0) + 0.08
            if self.NAPS == 1:
                ra = self.AP
            ajmin = abs(abs(I - l) - 0.5)
            ajmax = I + l + 0.5
            nj = int(round(ajmax - ajmin)) + 1
            Jv = ajmin + np.arange(nj)
            gJ = (2 * Jv + 1) / den
            diff = 2 * l + 1 - gJ.sum()
            Er, AJ, GT, GN, GG, GF = (par[:, i] for i in range(6))
            jidx = np.rint(np.abs(AJ) - ajmin).astype(int)
            kr = CWAVEN * awri / (awri + 1.0) * np.sqrt(np.abs(Er))
            Pr, Sr = pen_shift(l, kr * ra)
            self.groups.append(dict(l=l, ra=ra, aph=self.AP, awri=awri, gJ=gJ, diff=diff,
                                    Er=Er, GN=GN, GG=GG, GF=GF, jidx=jidx, Pr=Pr, Sr=Sr))

    def _mlbw_eval(self, E):
        st = np.zeros_like(E)
        sn = np.zeros_like(E)
        sg = np.zeros_like(E)
        sf = np.zeros_like(E)
        for grp in self.groups:
            l = grp['l']
            awri = grp['awri']
            k = CWAVEN * awri / (awri + 1.0) * np.sqrt(E)
            pifac = np.pi / (k * k)
            P, S = pen_shift(l, k * grp['ra'])
            phi = phase(l, k * grp['aph'])
            cos2p = 2.0 * np.sin(phi) ** 2    # 1 - cos(2 phi)
            sin2p = np.sin(2.0 * phi)
            Er, GN, GG, GF = grp['Er'], grp['GN'], grp['GG'], grp['GF']
            Pr, Sr = grp['Pr'], grp['Sr']
            erp = Er[None, :] + GN[None, :] * (Sr[None, :] - S[:, None]) / (2.0 * Pr[None, :])
            gne = GN[None, :] * P[:, None] / Pr[None, :]
            gtt = gne + GG[None, :] + GF[None, :]
            x = 2.0 * (E[:, None] - erp) / gtt
            comfac = 2.0 * gne / gtt / (1.0 + x * x)
            gJ = grp['gJ']
            nj = len(gJ)
            gres = gJ[grp['jidx']]
            cg = comfac * gres[None, :] / gtt
            sg += 2.0 * pifac * (cg * GG[None, :]).sum(axis=1)
            sf += 2.0 * pifac * (cg * GF[None, :]).sum(axis=1)
            el = np.zeros_like(E)
            for j in range(nj):
                m = grp['jidx'] == j
                s1 = comfac[:, m].sum(axis=1)
                s2 = (comfac[:, m] * x[:, m]).sum(axis=1)
                el += gJ[j] * ((cos2p - s1) ** 2 + (sin2p + s2) ** 2)
            el += 2.0 * grp['diff'] * cos2p
            sn += pifac * el
        st = sn + sg + sf
        return st, sn, sg, sf

    def evaluate(self, E, chunk=400):
        """Return (total, elastic, capture, fission) resonance cross sections (b)
        at energies E (eV); zero outside [EL, EH]."""
        E = np.asarray(E, float)
        out = np.zeros((4, len(E)))
        inside = (E >= self.EL) & (E <= self.EH)
        idx = np.nonzero(inside)[0]
        f = self._rm_eval if self.LRF == 3 else self._mlbw_eval
        for i0 in range(0, len(idx), chunk):
            ii = idx[i0:i0 + chunk]
            out[:, ii] = np.array(f(E[ii]))
        return out

    def node_energies(self):
        """Resonance energies and E_r +- multiples of the half width inside the range."""
        nodes = []
        for lg in self.rr['lgroups']:
            par = lg['par']
            if len(par) == 0:
                continue
            Er = par[:, 0]
            if self.LRF == 3:
                G = par[:, 2] + par[:, 3] + np.abs(par[:, 4]) + np.abs(par[:, 5])
            else:
                G = par[:, 2]
            for f in (0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 10.0):
                nodes.append(Er + f * G)
                nodes.append(Er - f * G)
        nodes = np.concatenate(nodes) if nodes else np.zeros(0)
        return nodes[(nodes > self.EL) & (nodes < self.EH)]
