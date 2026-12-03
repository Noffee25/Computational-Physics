"""Evaluate course-provided cross sections at reference energies.
usage: python course_xs_checks.py <u235fission.in>
(1) U-235 fission table (col1 E [MeV], col2 sigma_f [b]) interpolated log-log;
(2) carbon XSECT approximations copied from Materials/fermisubroutines.f."""
import sys
import numpy as np

d = np.loadtxt(sys.argv[1])
E, s = d[:, 0], d[:, 1]
order = np.argsort(E)
E, s = E[order], s[order]
print(f"u235fission.in: {len(E)} rows, E range {E.min():.3e} - {E.max():.3e} MeV")
for e_eV in (0.0253, 0.02, 1.0, 500.0, 1e6, 2e6):
    em = e_eV * 1e-6
    v = np.exp(np.interp(np.log(em), np.log(E), np.log(np.clip(s, 1e-30, None))))
    print(f"  sigma_f(U-235) at {e_eV:>10g} eV = {v:9.3f} b")

def xsect(ene_mev):
    x = ene_mev * 1e6
    xel = 5.0 if x < 1e4 else 10.5 - 1.346 * np.log10(x)
    if x < 1e3:
        xab = 6.442e-4 * x ** (-0.49421)
    elif x < 1e5:
        xab = 1.5e-5
    elif x < 5e6:
        xab = 2e-5
    else:
        xab = 4e-6 * np.exp(x * 3.2189e-7)
    return xel, xab

for e_eV in (0.02, 0.0253, 1.0, 500.0, 1e4, 1e6, 2e6):
    xel, xab = xsect(e_eV * 1e-6)
    print(f"  course XSECT carbon at {e_eV:>10g} eV: elastic {xel:.4f} b, absorption {xab*1e3:.4f} mb")

# carbon kinematics
A = 12.0
alpha = ((A - 1) / (A + 1)) ** 2
xi = 1 + alpha * np.log(alpha) / (1 - alpha)
print(f"carbon: alpha={alpha:.5f}, max fractional loss 1-alpha = 4A/(1+A)^2 = {1-alpha:.4f}, xi = {xi:.4f}")
print(f"  N(2 MeV -> 0.0253 eV) avg-log-decrement = ln(2e6/0.0253)/xi = {np.log(2e6/0.0253)/xi:.1f}")
print(f"  Reed head-on N: ln(E/E0)/(2 ln(11/13)) = {np.log(0.0253/2e6)/(2*np.log(11/13)):.1f}")
print(f"  N(2 MeV -> 500 eV) = {np.log(2e6/500)/xi:.1f}; N(2 MeV -> 0.1 eV) = {np.log(2e6/0.1)/xi:.1f}")
n = 1.62 / 12.011 * 6.02214076e23
print(f"  graphite 1.62 g/cc: n = {n:.4e} cm^-3 ; lambda_s(4.746 b) = {1/(n*4.746e-24):.3f} cm ; lambda_s(5 b) = {1/(n*5e-24):.3f} cm")
for N in (54, 100, 115):
    print(f"  sqrt(N)*2.6 cm for N={N}: {np.sqrt(N)*2.6:.1f} cm")
mu = 2 / (3 * A)
print(f"  mean cos(lab) = 2/(3A) = {mu:.4f}; transport mfp = lambda_s/(1-mu) = {2.6/(1-mu):.2f} cm")
# graphite thermal absorption mfp and diffusion length using Fermi Table VII sigma_a
for sa in (0.00479, 0.00353, 0.00668):
    lam_a = 1 / (n * sa * 1e-24)
    print(f"  sigma_a={sa*1e3:.2f} mb -> absorption mfp {lam_a/100:.1f} m ; L=sqrt(lam_tr*lam_a/3) = {np.sqrt(2.6/(1-mu)*lam_a/3):.1f} cm")
