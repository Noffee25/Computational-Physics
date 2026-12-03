#!/usr/bin/env python3
"""Derived lattice quantities for the LWR part of the PHYS250 HW5 extension.

Every input below is copied from a cited source (see
Claude/research/lwr_specs.md); this script only does arithmetic
(number densities, moderator-to-fuel volume ratios, H/U atom ratios).
Run:  python -I lwr_derived.py  > derived.json
"""
import json
import math

NA = 6.02214076e23          # 1/mol (exact, SI 2019)
BARN_CM = 1e-24             # cm^2
M_H, M_O = 1.00794, 15.9994  # standard atomic weights (g/mol)
M_H2O = 2 * M_H + M_O       # 18.01528 g/mol
M_U235, M_U238 = 235.0439299, 238.0507882


def n_per_bcm(rho, molar_mass):
    """number density in 1/(barn cm) for density rho [g/cm3]"""
    return rho * NA / molar_mass * BARN_CM


def uo2_molar_mass(w235):
    """UO2 molar mass for U-235 weight fraction w235 (U-234/236 ignored)"""
    mu = 1.0 / (w235 / M_U235 + (1.0 - w235) / M_U238)
    return mu + 2 * M_O, mu


def circle(r):
    return math.pi * r * r


def cell(name, pitch, r_fuel, r_clad_out, rho_w, n_u, hexagonal=False,
         r_hole=0.0, note=""):
    """Square (or hexagonal, pitch = flat-to-flat distance) pin cell."""
    a_cell = (math.sqrt(3) / 2 * pitch ** 2) if hexagonal else pitch ** 2
    a_mod = a_cell - circle(r_clad_out)
    a_fuel = circle(r_fuel) - circle(r_hole)
    n_h = 2 * n_per_bcm(rho_w, M_H2O)
    return {
        "case": name,
        "pitch_cm": pitch,
        "lattice": "hexagonal" if hexagonal else "square",
        "Vm_over_Vf": round(a_mod / a_fuel, 4),
        "water_density_g_cc": rho_w,
        "N_H_per_bcm": round(n_h, 6),
        "N_U_per_bcm": round(n_u, 6),
        "H_over_U_atom_ratio": round(n_h * a_mod / (n_u * a_fuel), 3),
        "H2O_over_U_molecular_ratio": round(0.5 * n_h * a_mod / (n_u * a_fuel), 3),
        "note": note,
    }


out = {}

# ---------------- water number densities (NIST WebBook / IAPWS-95) ----------
water = [
    ("20 C, 0.101325 MPa", 0.998207),
    ("25 C, 0.101325 MPa", 0.997048),
    ("279 C, 15.5132 MPa (2250 psia)", 0.766046),
    ("292 C (~565 K), 15.5132 MPa", 0.742432),
    ("565 K, 15.5132 MPa (VERA HZP)", 0.742719),
    ("585 K, 15.5132 MPa (VERA HFP core average)", 0.700484),
    ("300 C, 15.5132 MPa", 0.726539),
    ("310 C, 15.5132 MPa", 0.704786),
    ("320 C, 15.5132 MPa", 0.680240),
    ("600 K, 15.5132 MPa", 0.661183),
]
out["water"] = [
    {"state": s, "rho_g_cc": r,
     "N_H2O_per_cm3": float(f"{r * NA / M_H2O:.5e}"),
     "N_H2O_per_bcm": round(n_per_bcm(r, M_H2O), 6),
     "N_H_per_bcm": round(2 * n_per_bcm(r, M_H2O), 6),
     "N_O_per_bcm": round(n_per_bcm(r, M_H2O), 6)}
    for s, r in water
]

# ---------------- UO2 ----------------------------------------------------------
uo2 = []
for label, rho, w in [("95% TD (10.96*0.95 = 10.412 g/cc), 3.1 wt%", 10.412, 0.031),
                      ("95% TD, 4.95 wt%", 10.412, 0.0495),
                      ("VERA effective 10.257 g/cc, 3.1 wt%", 10.257, 0.031),
                      ("BEAVRS 3.1% region 10.30166 g/cc", 10.30166, 0.031)]:
    m, mu = uo2_molar_mass(w)
    n_uo2 = n_per_bcm(rho, m)
    uo2.append({"case": label, "M_UO2": round(m, 3), "N_U_per_bcm": round(n_uo2, 6),
                "N_U235_per_bcm": float(f"{n_uo2 * (w / M_U235) * mu:.5e}"),
                "N_O_per_bcm": round(2 * n_uo2, 6)})
out["uo2"] = uo2

# ---------------- pin cells -------------------------------------------------------
cells = []
nu_vera = 6.11864e-06 + 7.18132e-04 + 3.29861e-06 + 2.21546e-02   # VERA Table P1-4
cells.append(cell("VERA P1A (WBN1 17x17, HZP 565 K)", 1.26, 0.4096, 0.475,
                  0.742719, nu_vera, note="Vm excludes clad and gap; water at 0.743 g/cc"))
cells.append(cell("VERA lattice at 20 C water", 1.26, 0.4096, 0.475,
                  0.998207, nu_vera, note="cold lattice ratio"))
nu_beavrs31 = 5.7987e-06 + 7.2175e-04 + 2.2253e-02                  # BEAVRS Table 6
cells.append(cell("BEAVRS 17x17 OFA pin (HZP borated water 0.7406)", 1.25984, 0.39218,
                  0.45720, 0.740582068, nu_beavrs31))
cells.append(cell("BEAVRS pin at 20 C water", 1.25984, 0.39218, 0.45720,
                  0.998207, nu_beavrs31))
cells.append(cell("ORNL W17x17 STD (r_f 0.410, r_co 0.475) at 0.7427", 1.26, 0.410,
                  0.475, 0.742719, n_per_bcm(10.41, uo2_molar_mass(0.05)[0])))
# JEFF Report 15: cylindrical cell, equivalent square pitch 1.2 cm
nu_jeff = 0.00070803 + 0.022604
n_h_jeff = 0.066988
rho_jeff = 0.033494 * M_H2O / (NA * BARN_CM)
cells.append(cell("JEFF-15 UOX case 1 (293 K)", 1.2, 0.4, 0.45, rho_jeff, nu_jeff,
                  note="no gap; Zr clad 0.40-0.45 cm; H2O 0.033494/bcm"))
cells.append(cell("JEFF-15 UOX case 2 (0.7 x water density)", 1.2, 0.4, 0.45,
                  0.7 * rho_jeff, nu_jeff))
m_tmi, _ = uo2_molar_mass(0.0485)
cells.append(cell("UAM I-1 TMI-1 PWR HZP (551 K, 0.766)", 1.4427, 0.9391 / 2,
                  1.0928 / 2, 0.766, n_per_bcm(10.283, m_tmi)))
m_kr, _ = uo2_molar_mass(0.0186)
cells.append(cell("UAM/KRITZ-2:1 cold (19.7 C)", 1.485, 1.058 / 2, 1.225 / 2,
                  0.99823, n_per_bcm(10.145, m_kr)))
cells.append(cell("UAM/KRITZ-2:13 cold (22.1 C)", 1.635, 1.058 / 2, 1.225 / 2,
                  0.99777, n_per_bcm(10.145, m_kr)))
nu_dd = 5.81576e-6 + 7.23867e-4 + 2.23352e-2
cells.append(cell("Doppler-defect 3.1% (600 K dims, mit-crpg model)", 1.26678,
                  0.39398, 0.45972, 4.42326e-2 / 2 * M_H2O / (NA * BARN_CM), nu_dd))
m_vv, _ = uo2_molar_mass(0.033)
cells.append(cell("UAM Kozloduy-6 VVER-1000 HZP (0.767)", 1.275, 0.756 / 2, 0.91 / 2,
                  0.767, n_per_bcm(10.4, m_vv), hexagonal=True, r_hole=0.07))
m_bwr, _ = uo2_molar_mass(0.04)
cells.append(cell("GE14-like 10x10 (VERA-BWR) in-channel cell, 0% void 0.74",
                  1.3, 0.438, 0.515, 0.74, n_per_bcm(10.4, m_bwr),
                  note="excludes water rods/bypass; illustrative density"))
cells.append(cell("ATRIUM-10 (ORNL/TM-2021/2330) cell, 0% void 0.74", 1.295, 0.433,
                  0.503, 0.74, n_per_bcm(10.55, uo2_molar_mass(0.047)[0]),
                  note="excludes water channel/bypass; illustrative density"))
out["pin_cells"] = cells

# ---------------- assembly-averaged 17x17 (VERA geometry) -------------------------
a_asm = 21.50 ** 2
a_rods = 264 * circle(0.475)
a_gt_wall = 24 * (circle(0.602) - circle(0.561))
a_it_wall = circle(0.605) - circle(0.559)
a_mod = a_asm - a_rods - a_gt_wall - a_it_wall
a_fuel = 264 * circle(0.4096)
out["vera_assembly_average"] = {
    "Vm_over_Vf": round(a_mod / a_fuel, 4),
    "H_over_U_565K": round(2 * n_per_bcm(0.742719, M_H2O) * a_mod / (nu_vera * a_fuel), 3),
    "H_over_U_20C": round(2 * n_per_bcm(0.998207, M_H2O) * a_mod / (nu_vera * a_fuel), 3),
    "note": "21.50 cm pitch incl. 0.04 cm half-gap water; 24 GT + 1 IT walls removed",
}

# ---------------- Nguyen et al. 2021 (Sci. Rep. 11:12891) reference FA --------------
p, rf, rco = 1.2623, 0.40958, 0.47600
a_asm = 21.6038 ** 2
a_mod = a_asm - 264 * circle(rco) - 25 * (circle(0.602) - circle(0.561))
a_fuel = 264 * circle(rf)
nu5 = n_per_bcm(10.412, uo2_molar_mass(0.05)[0])
n_h = 2 * n_per_bcm(0.72266, M_H2O)
htu = n_h * a_mod / (nu5 * a_fuel)
conv = htu / (a_mod / a_fuel)          # H/U per unit Vm/Vf at 0.72266 g/cc
out["nguyen2021_check"] = {
    "HTU_reproduced": round(htu, 3),
    "Vm_over_Vf_assembly": round(a_mod / a_fuel, 3),
    "HTU_per_unit_VmVf_at_0.72266": round(conv, 4),
    "Vm_over_Vf_at_optimum_HTU_9": round(9.0 / conv, 2),
    "note": "assumes 95% TD UO2 (10.412 g/cc) and VERA guide-tube radii (paper does not list them)",
}

# ---------------- WBN1 (VERA Table 18) energy balance -> outlet temperature ---------
# NIST WebBook isobar at 15.5132 MPa (2250 psia): (T [C], rho [g/cc], h [kJ/kg])
nist_h = [(291.0, 0.744339, 1289.64), (292.0, 0.742432, 1294.92),
          (324.0, 0.669380, 1477.99), (325.0, 0.666551, 1484.37),
          (327.0, 0.660739, 1497.31), (328.0, 0.657751, 1503.88)]


def lin(x, pts, ix, iy):
    """piecewise-linear interpolation in a table sorted along column ix"""
    for a, b in zip(pts, pts[1:]):
        if a[ix] <= x <= b[ix]:
            return a[iy] + (b[iy] - a[iy]) * (x - a[ix]) / (b[ix] - a[ix])
    raise ValueError(x)


t_in = 565.0 - 273.15
h_in = lin(t_in, nist_h, 0, 2)
m_tot = 144.7e6 * 0.45359237 / 3600.0      # 144.7 Mlb/h -> kg/s
eb = {"T_in_C": round(t_in, 2), "h_in_kJ_per_kg": round(h_in, 2),
      "m_total_kg_s": round(m_tot), "power_MW": 3411}
for key, frac in [("vessel_mixed_mean", 1.0), ("core_exit_9pct_bypass", 0.91)]:
    dh = 3411e3 / (frac * m_tot)
    t_out = lin(h_in + dh, nist_h, 2, 0)
    eb[key] = {"dh_kJ_per_kg": round(dh, 1), "T_out_C": round(t_out, 1),
               "T_out_K": round(t_out + 273.15, 1), "T_out_F": round(t_out * 1.8 + 32, 1),
               "rho_out_g_cc": round(lin(t_out, nist_h, 0, 1), 4)}
out["wbn1_energy_balance"] = eb

# ---------------- boron ppm implied by tabulated moderator number densities ----------
M_B10, M_B11 = 10.0129370, 11.0093055


def boron_ppm(nb10, nb11, nh, no):
    m_b = nb10 * M_B10 + nb11 * M_B11
    return round(1e6 * m_b / (m_b + nh * M_H + no * M_O), 1)


out["implied_boron_ppm"] = {
    "BEAVRS_Table17": boron_ppm(7.9714e-6, 3.2247e-5, 4.9456e-2, 2.4673e-2),
    "VERA_P1_moderator_1A": boron_ppm(1.07070e-5, 4.30971e-5, 4.96224e-2, 2.48112e-2),
    "VERA_P1_moderator_1B": boron_ppm(9.52537e-6, 3.83408e-5, 4.41459e-2, 2.20729e-2),
    "Doppler_defect_600K_mitcrpg": boron_ppm(1.02133e-5, 4.11098e-5, 4.42326e-2, 2.21163e-2),
}
print(json.dumps(out, indent=1))
