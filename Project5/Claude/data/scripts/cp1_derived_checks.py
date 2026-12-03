"""Derived consistency checks on CP-1 numbers transcribed from
Fermi, Am. J. Phys. 20, 536 (1952) and Reed, Physics of the Manhattan Project (3rd ed., 2015).
usage: python cp1_derived_checks.py
All inputs below are transcribed values (journal page in comments)."""
import numpy as np

IN = 2.54        # cm
LB = 453.59237   # g
NA = 6.02214076e23

print("=== unit conversions ===")
a_lat = 8.25 * IN          # p.536/537/543/548
layer = 4.125 * IN         # p.537, 543, 549
print(f"lattice spacing 8.25 in = {a_lat:.3f} cm ; layer 4 1/8 in = {layer:.4f} cm ; 2 layers = {2*layer:.3f} cm")
Vcell = a_lat**3
print(f"cell volume = {Vcell:.1f} cm^3 = {(8.25/12)**3:.4f} ft^3 (paper: 0.324 cu ft, p.548)")
print(f"brick 4 1/8 x 4 1/8 x 16 1/2 in = {4.125*IN:.3f} x {4.125*IN:.3f} x {16.5*IN:.2f} cm ; volume {4.125*4.125*16.5*IN**3:.0f} cm^3 = cell/{Vcell/(4.125*4.125*16.5*IN**3):.2f}")

print("\n=== pile shape (p.536, 540, 541) ===")
a = b = 388.0; c = 309.0
Reff = np.sqrt(3.0 / (2/a**2 + 1/c**2))
print(f"R_eff from 3/R^2 = 1/a^2+1/b^2+1/c^2 : {Reff:.1f} cm (paper R=355 cm)")
B2 = (np.pi / Reff)**2
print(f"(pi/R)^2 = {B2*1e6:.1f} e-6 cm^-2 (paper 78.3e-6)")
print(f"implied L^2 for k=1.054: {(0.054)/B2:.0f} cm^2 ; R_c = pi*sqrt(L^2/(k-1)) check")
Vell = 4/3*np.pi*a*b*c
print(f"ellipsoid volume = {Vell:.3e} cm^3 (paper V=1.95e8 cc, p.541) = {Vell/Vcell:.0f} cells")
print(f"planned lattice sphere r=12 ft: V = {4/3*np.pi*12**3:.0f} ft^3 (paper 7200) -> {7200/0.324:.0f} cells (paper ~22,300)")
print(f"planned sphere 26 ft diam / 4.125 in layers = {26*12/4.125:.1f} layers (paper ~75); 57 layers = {57*4.125/12:.2f} ft = {57*layer:.0f} cm")

print("\n=== exponential piles (pp.543-545) ===")
for name, aeff, bb, L2, kpap in [("18 UO2/Speer", 256.9, 62.74, 712, 1.032),
                                ("27 UO2/AGOT", 256.9, 64.52, 666, 1.039),
                                ("29 metal/AGOT", 256.9, 71.10, 700, 1.07)]:
    invc2 = 2*np.pi**2/aeff**2 - 1/bb**2
    print(f"Pile {name}: 1/c^2 = 2pi^2/a^2 - 1/b^2 = {invc2*1e6:.1f}e-6 ; k = 1+L^2/c^2 = {1+L2*invc2:.4f} (paper {kpap})")
print(f"exp-pile side 99 in = {99*IN:.2f} cm vs effective a=256.9 cm ; height 123.75 in = {123.75/8.25:.0f} cells = {123.75*IN:.1f} cm")
print(f"positions 4->10 : 6 cells = {6*a_lat:.2f} cm (paper D=125.8 cm)")
print(f"Pile 18 b check: D/ln(I4/I10) = {125.8/np.log(34161/4587):.2f} cm (paper 62.74)")
print(f"Pile 27 b check: D/ln(I4/I10) = {125.8/np.log(35144/4977.7):.2f} cm (paper 64.52)")
print(f"Pile 29 b_m: 1/b_m = 1/b_o - ln(Ro/Rm)/A -> b_m = {1/(1/64.472 - np.log(7.021/6.219)/83.82):.2f} cm (paper 71.10)")
print(f"A=83.82 cm = {83.82/a_lat:.2f} cells (4 metal layers x 8.25 in = {4*a_lat:.2f} cm)")

print("\n=== lumps (Table IX p.550; Fig.4 p.548) ===")
rows = [("2 1/4-in cyl metal", 6.00, 18.0, 2060), ("3 1/4 pseudosphere UO2", 4.72, 6.10, 14840),
        ("3 1/4 pseudosphere U3O8", 3.99, 5.17, 1200), ("3-in cyl UO2", 4.56, 6.14, 540),
        ("3-in cyl U3O8", 3.97, 5.20, 840)]
MU, MO = 238.03, 15.999
fU = {"metal": 1.0, "UO2": MU/(MU+2*MO), "U3O8": 3*MU/(3*MU+8*MO)}
totU = 0; totN = 0; totW = 0
for name, wlb, rho, n in rows:
    m = wlb*LB; V = m/rho; req = (3*V/(4*np.pi))**(1/3)
    comp = "metal" if "metal" in name else ("U3O8" if "U3O8" in name else "UO2")
    totU += n*m*fU[comp]; totN += n; totW += n*wlb
    print(f"{name:26s}: m={m:7.1f} g  V={V:6.1f} cm^3  r_eq-sphere={req:5.3f} cm  U-mass frac={fU[comp]:.4f}  n*w={n*wlb:8.0f} lb")
print(f"totals: N={totN}, weight={totW:.0f} lb (paper 92,990 lb = 46.5 t), uranium content = {totU/1e6:.2f} t (metric)")
# metal cylinder length
Vm = 6.0*LB/18.0; r = 2.25*IN/2
print(f"metal cylinder: d=2.25 in -> implied length = {Vm/(np.pi*r**2):.2f} cm = {Vm/(np.pi*r**2)/IN:.2f} in")
print(f"Pile 29 metal 2.7 kg -> {2700/18:.0f} cm^3 -> length {2700/18/(np.pi*r**2)/IN:.2f} in")
# pseudosphere from die drawing
def pseudo(D, flat):
    R = D/2; rr = flat/2; h = R - rr; Ls = D - 2*h
    Vc = np.pi*R**2*Ls; Vf = np.pi*h/3*(R**2 + R*rr + rr**2)
    return Vc + 2*Vf
Vdie = pseudo(3+7/32, 1.605)*IN**3
Vnom = pseudo(3.25, 1.605*3.25/(3+7/32))*IN**3
print(f"pseudosphere from die (D=H=3 7/32 in, 45deg chamfers, flat 1.605 in): V={Vdie:.1f} cm^3 -> {Vdie*6.10:.0f} g at 6.10 g/cc")
print(f"pseudosphere nominal 3 1/4 in, same proportions: V={Vnom:.1f} cm^3 -> {Vnom*6.10:.0f} g at 6.10 g/cc")
print(f"3x3 in cylinder V = {np.pi*1.5**2*3*IN**3:.1f} cm^3")

print("\n=== cell composition ===")
for lab, mlump, rholump, rhog, ratio_pap in [("oxide (Pile 18, Speer 1.54)", 2143, 6.10, 1.54, 6.4),
                                            ("oxide (Pile 27, AGOT 1.62)", 2143, 6.10, 1.62, 6.4),
                                            ("metal (Pile 29, AGOT 1.62)", 2700, 18.0, 1.62, 5.1)]:
    Vl = mlump/rholump; Vg = Vcell - Vl; mg = Vg*rhog
    mU = mlump*(fU["UO2"] if rholump < 10 else 1.0)
    print(f"{lab}: V_lump={Vl:.0f} cm^3, V_graphite/V_lump={Vg/Vl:.1f}, m_graphite={mg:.0f} g, "
          f"graphite/lump weight={mg/mlump:.2f} (paper {ratio_pap}), C/U atoms={mg/12.011/(mU/MU):.0f}, "
          f"rho_g implied by paper ratio={ratio_pap*mlump/Vg:.3f}")

print("\n=== Table I approach to criticality (p.537) ===")
L = np.array([15, 19, 23, 25, 29, 33, 36, 41, 45, 47, 51, 54])
A = np.array([42, 78, 119, 148, 221, 345, 470, 350, 1360, 1940, 4400, 12400])
R = np.array([128, 158, 187, 200, 225, 248, 265, 288, 308, 317, 332, 344])
Q = np.array([390, 320, 294, 270, 229, 178, 149, 98, 70, 52, 25, 9.5])
print("recomputed R^2/A vs printed:")
for l, aa, rr, q in zip(L, A, R, Q):
    print(f"  layer {l:2d}: R^2/A = {rr**2/aa:7.1f}  printed {q}")
print(f"  layer 41: printed R^2/A=98 implies A = {288**2/98:.0f} (printed A=350 is presumably a misprint for ~850)")
for lo in (15, 29, 41):
    m = L >= lo
    p = np.polyfit(L[m], Q[m], 1)
    print(f"linear fit of printed R^2/A for layers >= {lo}: zero at layer {-p[1]/p[0]:.1f}")
p = np.polyfit(R[L >= 29], Q[L >= 29], 1)
print(f"linear fit vs R_eff (layers>=29): zero at R_eff = {-p[1]/p[0]:.0f} cm (final R_eff at layer 57 = 356 cm)")

print("\n=== critical size predicted from exponential-pile Laplacians (p.540 Table III) ===")
for lab, lap in [("weighted average from exp. piles", 73.4e-6), ("observed from critical dims", 78.3e-6),
                 ("metal lattice", 101.7e-6), ("oxide/AGOT lattice", 59e-6), ("oxide/Speer", 45e-6)]:
    print(f"  {lab:34s}: nabla^2={lap*1e6:6.1f}e-6 -> bare critical sphere radius pi/sqrt = {np.pi/np.sqrt(lap):6.1f} cm")
print("  -> observed R_eff = 355 cm; weighted exp.-pile prediction ~367 cm (3% larger)")
print("  critical sphere volume (oxide/AGOT only): %.2e cm^3 = %.0f cells" % (4/3*np.pi*(np.pi/np.sqrt(59e-6))**3,
      4/3*np.pi*(np.pi/np.sqrt(59e-6))**3/Vcell))

print("\n=== split of Fermi's migration area L^2 = lambda*Lambda/3 + r0^2/4 (Eq. 5a) [DERIVED, standard theory] ===")
# thermal diffusion area in lattice ~ (1-f) * L_C^2 (homogenised-cell approximation)
for lab, L2, f, rho, L16 in [("Pile 18 (Speer 1.54)", 712, 0.866, 1.54, 48.35),
                            ("Pile 27 (AGOT 1.62)", 666, 0.869, 1.62, 50.5),
                            ("Pile 29 metal (AGOT 1.62, lots 10/11)", 700, 0.871, 1.62, 51.55)]:
    Lc2 = (L16 * 1.6 / rho) ** 2
    Lth2 = (1 - f) * Lc2
    tau = L2 - Lth2
    print(f"  {lab:38s}: L_C^2={Lc2:6.0f} cm^2, (1-f)L_C^2={Lth2:5.0f} cm^2, implied age tau={tau:5.0f} cm^2 (sqrt={np.sqrt(tau):.1f} cm), tau scaled to rho=1.6: {tau*(rho/1.6)**2:.0f}")

print("\n=== Table I: extrapolate R_eff^2/A to zero (one-group theory: R^2/A ~ 1 - R^2/Rc^2) ===")
m = (L >= 29) & (L != 41)          # skip the misprinted row
p = np.polyfit(R[m] ** 2, Q[m], 1)
Rc = np.sqrt(-p[1] / p[0])
Lc = np.interp(Rc, R, L) if Rc <= R.max() else L[-1] + (Rc - R[-1]) / ((R[-1] - R[-2]) / (L[-1] - L[-2]))
print(f"  fit Q vs R^2 (layers 29-54, excl. 41): R_c = {Rc:.0f} cm -> layer ~{Lc:.1f}")
m2 = (L >= 45)
p2 = np.polyfit(L[m2], Q[m2], 1)
print(f"  straight line through last 4 points (45-54) vs layer: zero at layer {-p2[1]/p2[0]:.1f}")
p3 = np.polyfit(L[-2:], Q[-2:], 1)
print(f"  chord through layers 51, 54: zero at layer {-p3[1]/p3[0]:.1f}  (Fermi: 'about the 56th layer')")
print("\n=== tonnage conversions ===")
print(f"  graphite 771,000 lb = {771000*LB/1e6:.1f} t (metric); uranium compounds 92,990 lb = {92990*LB/1e6:.1f} t; metal 12,400 lb = {12400*LB/1e6:.2f} t")
