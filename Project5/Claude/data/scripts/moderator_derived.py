"""Derived moderator / lattice numbers used to cross-check the literature values
collected in Claude/research/moderator_constants.{json,md}.

Pure python (no external data files).  Every input number below is taken from a
cited source (see comments); the outputs are *derived*, not literature values.

Run:  python -I moderator_derived.py
"""
import math

NA = 6.02214076e23
BARN = 1e-24

# ---------------------------------------------------------------- inputs ----
A_C, M_C = 12.0, 12.011          # mass number / molar mass of natural carbon
RHO_C = 1.60                     # reference graphite density (ANL-5800 uses 1.60 g/cc)
SIG_S_C_FREE = 4.740             # b, free-atom natural C (Atlas 2018 via Pritychenko 2025 Tab.1)
SIG_S_C_BOUND = 5.551            # b, bound natural C (Sears 1992 / NIST)
SIG_A_C_SEARS = 0.00350          # b, 2200 m/s, natural C (Sears 1992 / NIST)
SIG_A_C_ENDF81 = 0.003860        # b, 12C capture, ENDF/B-VIII.1 (Pritychenko 2025 Tab.3)
SIG_A_C_OLD = 0.0034             # b, value used in older textbooks (task statement range)
SIG_A_AGOT = 0.00484             # b, Fermi 1952 Table VII, AGOT lot T10 (sigma_a = 12.8e-24/L^2)
LAMBDA_TR_C = 2.53               # cm, thermal transport mfp at 1.60 g/cc (ANL-5800 Tab.3-12)

SIG_S_H_FREE = 20.491            # b, free-atom H (Atlas 2018 via Pritychenko 2025 Tab.1)
SIG_S_H_BOUND = 82.02            # b, bound H (Sears 1992)
SIG_A_H = 0.3326                 # b (Sears 1992; Atlas)
SIG_S_O_FREE = 3.761             # b, free-atom 16O (Atlas via Pritychenko 2025)
SIG_A_O = 0.00019                # b (Sears 1992)

# U thermal constants (2200 m/s)
SIGF5 = 587.3                    # b, 2017 standards (Carlson et al. 2018, Table XI)
SIGG5 = 99.5                     # b, idem
NU5 = 2.425                      # nu-bar total, idem
SIGG8 = 2.683                    # b, ENDF/B-VIII.1 (Pritychenko 2025) ; Atlas 2.682(19)
GA5, GF5 = 0.979, 0.976          # Westcott g-factors, U-235, 20 C (Carlson 2018 Table X)
X5 = 0.007204                    # 235U atom fraction in natural U (IUPAC; 0.7204 at.%)
X8 = 0.992742
SIG_P_U8 = 9.3                   # b, approx. potential scattering of 238U (assumption)

# ANL-5800 (2nd ed., 1963) Table 3-51, I_eff(NN) of 238U in homogeneous mixtures, 300 K
# sigma_p (b per 238U atom) -> I_eff (b); includes 1/v capture above 0.4 eV.
IEFF_300K = [(5, 6.15), (10, 8.34), (20, 11.45), (30, 13.85), (40, 15.86), (50, 17.63),
             (100, 24.52), (200, 34.17), (300, 41.55), (400, 47.77), (600, 58.22),
             (800, 67.00), (1000, 74.68), (1500, 90.68), (2000, 103.63), (2500, 114.52),
             (3000, 123.88), (4000, 139.28), (5000, 151.55), (10000, 188.78), (100000, 258.29)]


def xi(A):
    """mean logarithmic energy decrement for elastic, isotropic-CM scattering"""
    if A == 1:
        return 1.0
    a = ((A - 1.0) / (A + 1.0)) ** 2
    return 1.0 + a * math.log(a) / (1.0 - a)


def interp_loglog(table, x):
    xs = [t[0] for t in table]
    if x <= xs[0]:
        return table[0][1]
    if x >= xs[-1]:
        return table[-1][1]
    for (x0, y0), (x1, y1) in zip(table, table[1:]):
        if x0 <= x <= x1:
            t = math.log(x / x0) / math.log(x1 / x0)
            return math.exp(math.log(y0) + t * math.log(y1 / y0))


def class_xsect(e_ev):
    """XSECT from the class file fermisubroutines.f (barns)"""
    x = e_ev
    xel = 5.0 if x < 1e4 else 10.5 - 1.346 * math.log10(x)
    if x < 1e3:
        xab = 6.442e-4 * x ** (-0.49421)
    elif x < 1e5:
        xab = 1.5e-5
    elif x < 5e6:
        xab = 2.0e-5
    else:
        xab = 4.0e-6 * math.exp(x * 3.2189e-7)
    return xel, xab


def main():
    out = []
    p = out.append
    # --- slowing-down kinematics
    for name, A in (("H", 1), ("C", 12), ("O", 16), ("U238", 238)):
        a = ((A - 1) / (A + 1)) ** 2
        p(f"{name:5s} A={A:4d} alpha={a:.4f} xi={xi(A):.4f} mu_bar_lab=2/(3A)={2/(3*A):.4f} "
          f"N(2 MeV->0.025 eV)={math.log(2e6/0.025)/xi(A):.1f}")
    # light water xi weighted with free-atom (epithermal) scattering
    xi_w = (2 * SIG_S_H_FREE * xi(1) + SIG_S_O_FREE * xi(16)) / (2 * SIG_S_H_FREE + SIG_S_O_FREE)
    p(f"H2O xi (free-atom weighted) = {xi_w:.4f};  N(2MeV->0.025eV) = {math.log(2e6/0.025)/xi_w:.1f}")
    # Reed head-on estimate
    n_head = math.log(0.0253 / 2e6) / (2 * math.log(11 / 13))
    p(f"Reed head-on-collision estimate N = {n_head:.1f} (Reed quotes ~54)")

    # --- graphite number density and mean free paths
    n_c = RHO_C * NA / M_C
    p(f"graphite N(1.60 g/cc) = {n_c:.4e} /cc ; N(1.62) = {1.62*NA/M_C:.4e} ; N(1.70) = {1.70*NA/M_C:.4e}")
    lam_s = 1 / (n_c * SIG_S_C_FREE * BARN)
    lam_tr_epi = lam_s / (1 - 2 / (3 * A_C))
    p(f"graphite epithermal lambda_s = {lam_s:.3f} cm, lambda_tr = {lam_tr_epi:.3f} cm, "
      f"xi*Sigma_s = {xi(12)*n_c*SIG_S_C_FREE*BARN:.4f} 1/cm")
    # --- graphite thermal diffusion length L = sqrt(D/Sigma_a_bar), 1/v absorption Maxwellian average
    D = LAMBDA_TR_C / 3
    for lab, sa in (("Sears 3.50 mb", SIG_A_C_SEARS), ("old 3.4 mb", SIG_A_C_OLD),
                    ("ENDF/B-VIII.1 12C 3.86 mb", SIG_A_C_ENDF81), ("CP-1 AGOT T10 4.84 mb", SIG_A_AGOT)):
        sa_bar = math.sqrt(math.pi) / 2 * sa      # Maxwellian average at T = 293.6 K for 1/v absorber
        Sa = n_c * sa_bar * BARN
        L2 = D / Sa
        p(f"graphite L ({lab}): Sigma_a_bar={Sa:.3e} 1/cm  L^2={L2:.0f} cm^2  L={math.sqrt(L2):.1f} cm")
    # Fermi 1952 Table VII relation sigma_a = 12.8e-24 / L_1.6^2  -> implied D
    p(f"Fermi 1952 sigma_a=12.8e-24/L^2 implies D = 12.8e-24*N = {12.8e-24*n_c:.3f} cm (lambda_tr = {3*12.8e-24*n_c:.2f} cm)")
    # age from 1.46 eV to thermal (Fermi age theory, constant cross sections)
    D_epi = lam_tr_epi / 3
    xs = xi(12) * n_c * SIG_S_C_FREE * BARN
    for e_low in (0.0253, 0.1, 0.2):
        p(f"graphite d_tau(1.46 eV -> {e_low} eV) = {D_epi/xs*math.log(1.46/e_low):.1f} cm^2")
    # density scaling of the In age
    p(f"tau(In) Hendrie 285.33 cm^2 @1.674 -> @1.60: {285.33*(1.674/1.60)**2:.1f} cm^2 ; "
      f"Hill r^2/6 = {1864/6:.1f} cm^2 ; Galanin A_CC=32e-4 @1.67 -> tau={1/32e-4:.0f} cm^2 -> @1.60 {1/32e-4*(1.67/1.60)**2:.0f} cm^2")

    # --- light water
    n_w = 1.0 * NA / 18.015
    sa_w = 2 * SIG_A_H + SIG_A_O
    Sa_w_bar = n_w * math.sqrt(math.pi) / 2 * sa_w * BARN
    for D_w in (0.142, 0.16):
        p(f"H2O: Sigma_a(2200)={n_w*sa_w*BARN:.4f} 1/cm, Sigma_a_bar={Sa_w_bar:.4f} 1/cm, D={D_w} cm -> L={math.sqrt(D_w/Sa_w_bar):.2f} cm")
    # free-atom H: from scattering lengths (Brown 2018): a0=-23.719 fm (singlet), a1=5.414 fm (triplet)
    a0, a1 = -23.719, 5.414
    sig_free = math.pi * (a0**2 + 3 * a1**2) / 100.0
    p(f"free-atom H scattering from a0,a1 = {sig_free:.2f} b ; bound = 4x free = {4*sig_free:.1f} b (Sears 82.02 b)")
    # free <-> bound conversions
    for name, sb, A in (("C", SIG_S_C_BOUND, 12.011), ("O", 4.232, 15.999), ("Zr", 6.46, 91.22), ("U238", 8.871, 238.05)):
        p(f"{name}: bound {sb} b -> free {sb*(A/(A+1))**2:.3f} b")

    # --- class subroutine XSECT values
    for e in (0.02, 0.0253, 1.0, 1.46, 100.0, 1e4, 1e6):
        el, ab = class_xsect(e)
        p(f"class XSECT(E={e:g} eV): elastic={el:.3f} b  absorption={ab*1e3:.3f} mb")

    # --- eta of natural uranium
    r = X8 / X5
    eta_2200 = NU5 * SIGF5 / ((SIGF5 + SIGG5) + r * SIGG8)
    eta_max = NU5 * SIGF5 * GF5 / ((SIGF5 + SIGG5) * GA5 + r * SIGG8 * 1.002)
    p(f"eta(nat U): 2200 m/s = {eta_2200:.4f} ; Maxwellian 20C (Westcott g) = {eta_max:.4f}")
    sa_u_nat = X5 * (SIGF5 + SIGG5) + X8 * SIGG8
    p(f"sigma_a(nat U, 2200 m/s) = {sa_u_nat:.3f} b (Sears elemental U: 7.57 b)")

    # --- homogeneous natural U + graphite: k_inf(C/U)
    p("homogeneous nat-U/graphite (eps=1, 300 K, I_eff from ANL-5800 Tab.3-51):")
    p("   C/U   sigma_p/U8   I_eff    p       f(3.5mb)  k(3.5mb)  f(4.8mb)  k(4.8mb)")
    best = {}
    for cu in (50, 100, 150, 200, 250, 300, 350, 400, 450, 500, 600, 700, 800, 1000):
        sig_p = (cu * SIG_S_C_FREE + SIG_P_U8 * X8 + 15.0 * X5) / X8
        ieff = interp_loglog(IEFF_300K, sig_p)
        xis = (cu * xi(12) * SIG_S_C_FREE + xi(238) * SIG_P_U8) / X8   # per 238U atom
        pres = math.exp(-ieff / xis)
        row = [cu, sig_p, ieff, pres]
        for sac in (0.00350, 0.00480):
            # thermal averaging: U-235 non-1/v via Westcott g; C and U-238 1/v
            sa_u = X5 * (SIGF5 + SIGG5) * GA5 + X8 * SIGG8 * 1.002
            f = sa_u / (sa_u + cu * sac)
            k = eta_max * pres * f
            row += [f, k]
            key = sac
            if key not in best or k > best[key][1]:
                best[key] = (cu, k)
        p("  {:5d} {:9.0f} {:8.2f} {:7.4f}   {:7.4f}  {:7.4f}   {:7.4f}  {:7.4f}".format(*row))
    for sac, (cu, k) in best.items():
        p(f"   max k_inf (sigma_a,C={sac*1e3:.1f} mb) = {k:.3f} at C/U ~ {cu}")
    # CP-1 implied migration areas
    for lab, k, b2 in (("Pile 27 UO2-AGOT", 1.039, 58.9e-6), ("Pile 18 UO2-Speer", 1.032, 45e-6),
                       ("Pile 29 metal-AGOT", 1.07, 101.2e-6), ("CP-1 average (R=355 cm)", 1.054, 78.3e-6)):
        p(f"{lab}: M^2 = (k-1)/B^2 = {(k-1)/b2:.0f} cm^2")
    p(f"CP-1: (pi/355 cm)^2 = {(math.pi/355)**2:.3e} cm^-2")
    # Fermi effective radius for the ellipsoid 388/388/309 cm
    reff = math.sqrt(3 / (2 / 388**2 + 1 / 309**2))
    p(f"Fermi Eq.(1) R_eff for semi-axes 388,388,309 cm = {reff:.1f} cm")
    # bare sphere critical radius for k_inf, M^2 (modified one group, no extrapolation)
    for k, m2 in ((1.054, 690), (1.07, 700), (1.039, 666)):
        p(f"bare sphere R_c = pi*M/sqrt(k-1): k={k}, M^2={m2} -> {math.pi*math.sqrt(m2/(k-1)):.0f} cm")
    # ANL-5800 Table 4-72 (Atomics International, 1-in nat-U rods in AGOT)
    for lat, L2, tau, b2 in (("7 in", 268.82, 302.3, 1.778e-4), ("9.5 in", 467.29, 291.6, 0.401e-4),
                             ("12 in", 689.66, 300.0, -0.749e-4)):
        m2 = L2 + tau
        p(f"AI lattice {lat}: M^2 = {m2:.0f} cm^2 ; k_inf(1-group)={1+m2*b2:.3f} ; "
          f"k_inf(age-diff)={(1+L2*b2)*math.exp(b2*tau):.3f}")
    # --- AI lattices: four-factor product with measured p (Table 4-71) and f (Table 4-70)
    for lat, eta, eps, p_meas, p_calc, f in (("7 in", 1.330, 1.024, 0.865, 0.9090, 0.8932),
                                             ("9.5 in", 1.330, 1.024, 0.927, 0.9326, 0.8115),
                                             ("12 in", 1.330, 1.024, 0.962, 0.9471, 0.7187)):
        p(f"AI lattice {lat}: eta*eps*p*f with measured p = {eta*eps*p_meas*f:.3f}; with calculated p = {eta*eps*p_calc*f:.3f}")
    extra(p)
    print("\n".join(out))


def extra(p):
    """additional derived numbers (natural Zr, free-gas H, CP-1 cell, critical sizes)"""
    # natural Zr capture at 0.0253 eV from isotopes
    ab = {90: 51.45, 91: 11.32, 92: 17.19, 94: 17.28, 96: 2.76}          # at.% (NIST/Sears table)
    endf81 = {90: 1.025e-2, 91: 1.205, 92: 2.264e-1, 94: 4.995e-2, 96: 2.031e-2}   # Pritychenko 2025 Tab.3
    atlas = {90: 0.014, 91: 1.30, 92: 0.131, 94: 0.0511, 96: 0.0211}               # idem, Atlas column
    for lab, d in (("ENDF/B-VIII.1", endf81), ("Atlas 2018", atlas)):
        s = sum(ab[k] / 100 * d[k] for k in ab)
        p(f"Zr(nat) capture from isotopes ({lab}) = {s:.4f} b (Sears elemental: 0.185 b)")
    # free-gas (293.6 K) effective elastic cross section at E = kT for a constant sigma_free
    for name, A, sfree in (("H", 1.0, 20.43), ("C12", 12.0, 4.746), ("O16", 16.0, 3.761)):
        x = math.sqrt(A * 0.0253 / 0.0253)
        fac = (1 + 1 / (2 * x * x)) * math.erf(x) + math.exp(-x * x) / (x * math.sqrt(math.pi))
        p(f"free-gas factor at E=kT, {name}: {fac:.4f} -> {sfree*fac:.2f} b")
    # CP-1 cell (Fermi 1952): cubic cell 8.25 in, UO2 pseudosphere 2140 g at 6.1 g/cc, metal 6.0 lb at 18 g/cc
    a = 8.25 * 2.54
    vcell = a ** 3
    p(f"CP-1 cell: a = {a:.3f} cm, V = {vcell:.0f} cm^3 = {vcell/28316.85:.3f} ft^3 (Fermi: 0.324 cu ft)")
    for lab, m, rho, M in (("UO2 lump", 2140.0, 6.10, 270.03), ("metal lump", 6.0 * 453.592, 18.0, 238.03)):
        v = m / rho
        r = (3 * v / (4 * math.pi)) ** (1 / 3)
        p(f"{lab}: V = {v:.0f} cm^3, equal-volume sphere r = {r:.2f} cm (d = {2*r/2.54:.2f} in), "
          f"fuel volume fraction = {v/vcell:.4f}")
    for lab, wr, M in (("UO2 / Speer (Pile 18, graphite:UO2 weight 6.4)", 6.4, 270.03),
                       ("metal / AGOT (Pile 29, graphite:U weight 5.1)", 5.1, 238.03)):
        p(f"{lab}: C/U atom ratio = {wr*M/12.011:.0f}")
    # extrapolation distance and critical sizes
    p(f"graphite thermal extrapolation distance 0.7104*lambda_tr(2.53 cm) = {0.7104*2.53:.2f} cm")
    for k, L2, tau in ((1.054, 380.0, 310.0), (1.07, 390.0, 310.0), (1.30, 2.0, 28.0)):
        M2 = L2 + tau
        b1 = (k - 1) / M2
        b2 = (-M2 + math.sqrt(M2 * M2 + 4 * L2 * tau * (k - 1))) / (2 * L2 * tau)
        lo, hi = 1e-8, 1.0                      # age-diffusion: k exp(-B2 tau) = 1 + L2 B2
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if k * math.exp(-mid * tau) - (1 + L2 * mid) > 0:
                lo = mid
            else:
                hi = mid
        b3 = 0.5 * (lo + hi)
        p(f"k_inf={k}, L2={L2}, tau={tau}: bare-sphere R (extrapolated) one-group {math.pi/math.sqrt(b1):.1f} cm, "
          f"two-group {math.pi/math.sqrt(b2):.1f} cm, age-diffusion {math.pi/math.sqrt(b3):.1f} cm")
    # Hanford reactor graphite: L = 54 cm at 1.60 g/cc -> implied 2200 m/s absorption (1/v)
    n_c = 1.60 * NA / M_C
    for L in (54.0, 54.4, 59.0):
        Sa = (2.53 / 3) / L ** 2
        sa2200 = Sa / n_c / BARN / (math.sqrt(math.pi) / 2)
        p(f"graphite L = {L} cm (lambda_tr 2.53 cm) -> sigma_a(2200 m/s) = {sa2200*1e3:.2f} mb; "
          f"Fermi relation 12.8e-24/L^2 -> {12.8/L**2*1e3:.2f} mb")
    # thermal-flux fission mean free path in natural and 4% U metal (course slide check)
    nU = 19.0 * NA / 238.03
    for x5 in (0.0072, 0.04):
        p(f"U metal 19 g/cc, x5={x5}: fission mfp (587 b, 2200 m/s) = {1/(nU*x5*587.3*BARN):.2f} cm")
    # optimum water/fuel volume ratio 2 -> square pitch / fuel diameter (bare rods)
    p(f"V_w/V_f = 2 in a square lattice (no clad) -> pitch/d = {math.sqrt(3*math.pi/4):.3f}")


if __name__ == "__main__":
    main()
