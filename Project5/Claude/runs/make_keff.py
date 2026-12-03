"""MODEL B (full physics) production runs: k-infinity / k-eff by power iteration.

Studies are listed in STUDIES; each (study, parameter value) is one job.
Run:  python3 -I make_keff.py study1 [study2 ...]      (NCPU env var = cores)
Summaries: runs/keff/<job>_summary.txt ; collected by collect_keff().
"""
import sys, pathlib, json
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import runlib

OUT = pathlib.Path(__file__).resolve().parent / 'keff'

# ---------------------------------------------------------------- inputs
# CP-1 lumps (Fermi, Am. J. Phys. 20, 536 (1952)); see research/cp1_facts.md
R_UO2, RHO_UO2 = 4.375, 6.1       # 2140 g pressed UO2 pseudo-sphere, equal-volume sphere
R_MET, RHO_MET = 3.305, 18.0      # 6.0 lb (2722 g) cast-metal cylinder (Table IX), equal-volume sphere
RHO_C = 1.62                      # graphite (Reed; AGOT)
P_CP1 = 20.955                    # 8.25 in
# PWR 17x17 rod (see research/lwr_specs.md)
ROD = dict(rfuel=0.4096, rgap=0.4180, rclad=0.4750)     # VERA / Westinghouse 17x17 (0.374-in rod)
RHO_FUEL_PWR, ENR_PWR = 10.257, 0.031                  # VERA problem 1: 94.5 % TD, 3.1 w/o
RHO_HFP, T_HFP = 0.700, '900'                          # hot full power: core-average water, fuel temperature
RHO_COLD = 0.998                                       # 20 C water
IMP_AGOT = 0.63                                        # mb per C atom: class carbon (3.97 mb) -> AGOT (about 4.6 mb)
# JEFF Report 15 (OECD/NEA 1999) UOX pin cell, 293 K: number densities in atoms/(b cm)
JEFF15 = dict(nd_u235=7.0803e-4, nd_u238=2.2604e-2, nd_ofuel=4.6624e-2, nd_zr=4.3241e-2,
              nd_h=6.6988e-2, nd_ow=3.3414e-2)
JEFF15_VOID = dict(nd_h=4.6892e-2, nd_ow=2.3390e-2)    # case 2: 30 % lower water density

CP1_PITCHES_UO2 = [10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 16.0, 17.0, 18.0, 19.0, 20.0, P_CP1, 22.0, 23.0,
                   24.0, 25.0, 26.0, 27.0, 28.0, 30.0, 32.0, 35.0, 38.0, 42.0, 46.0, 50.0, 60.0]
CP1_PITCHES_MET = [8.0, 9.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 16.0, 17.0, 18.0, 19.0, 20.0, P_CP1,
                   22.0, 23.0, 24.0, 25.0, 26.0, 27.0, 28.0, 30.0, 32.0, 35.0, 38.0, 42.0, 46.0, 50.0]
CP1_PITCHES_MET_FIX = [10.0, 12.0, 14.0, 15.0, 16.0, 17.0, 18.0, 19.0, 20.0, P_CP1, 22.0, 24.0, 26.0, 28.0,
                       32.0, 38.0, 46.0]
HOMOG_PITCHES_UO2 = [14.0, 18.0, P_CP1, 24.0, 28.0, 32.0, 38.0, 46.0, 60.0]
HOMOG_PITCHES_MET = [12.0, 16.0, P_CP1, 24.0, 28.0, 32.0, 38.0, 46.0]
LWR_PITCHES = [round(0.98 + 0.04 * i, 3) for i in range(0, 39)] + [2.6, 2.8, 3.0, 3.4, 4.0]

CYC = dict(npercycle=20000, ninactive=30, nactive=120)
CYC_W = dict(npercycle=20000, ninactive=30, nactive=120)
CYC_BENCH = dict(npercycle=50000, ninactive=40, nactive=300)

def cp1(fuel, r, rho, pitch, **kw):
    d = dict(mode='keff', geom='sphere', moderator='graphite', fuel=fuel, rfuel=r, rho_fuel=rho,
             rho_mod=RHO_C, enrich=0.00711, tfuel='293.6', pitch=pitch, tallies=False)
    d.update(CYC); d.update(kw); return d

def lwr(pitch, rho_w=RHO_HFP, tf=T_HFP, enr=ENR_PWR, **kw):
    d = dict(mode='keff', geom='rod', moderator='water', fuel='UO2', clad='Zr', rho_fuel=RHO_FUEL_PWR,
             rho_mod=rho_w, enrich=enr, tfuel=tf, tmod='293.6', pitch=pitch, tallies=False)
    d.update(ROD); d.update(CYC_W); d.update(kw); return d

def study_jobs(name):
    J = []
    if name == 'B_uo2':
        J = [(f'{name}_p{p:07.3f}', cp1('UO2', R_UO2, RHO_UO2, p)) for p in CP1_PITCHES_UO2]
    elif name == 'B_uo2_fix':
        J = [(f'{name}_p{p:07.3f}', cp1('UO2', R_UO2, RHO_UO2, p, eloss_fix=True)) for p in CP1_PITCHES_UO2]
    elif name == 'B_metal':
        J = [(f'{name}_p{p:07.3f}', cp1('Umetal', R_MET, RHO_MET, p)) for p in CP1_PITCHES_MET]
    elif name == 'B_metal_fix':                # subset of the metal pitches
        J = [(f'{name}_p{p:07.3f}', cp1('Umetal', R_MET, RHO_MET, p, eloss_fix=True)) for p in CP1_PITCHES_MET_FIX]
    elif name == 'B_uo2_homog':                # same atoms spread uniformly over the cell (coarse scan)
        J = [(f'{name}_p{p:07.3f}', cp1('UO2', R_UO2, RHO_UO2, p, geom='homog', homog_cell='sphere'))
             for p in HOMOG_PITCHES_UO2]
    elif name == 'B_metal_homog':
        J = [(f'{name}_p{p:07.3f}', cp1('Umetal', R_MET, RHO_MET, p, geom='homog', homog_cell='sphere'))
             for p in HOMOG_PITCHES_MET]
    elif name == 'B_cp1_tallies':
        # pictures (flux maps, spectra, trajectories): corrected (ATAN2) kinematics
        J = [(f'{name}_uo2', cp1('UO2', R_UO2, RHO_UO2, P_CP1, tallies=True, ntraj=60, nmesh=64,
                                 npercycle=40000, nactive=200, eloss_fix=True)),
             (f'{name}_metal', cp1('Umetal', R_MET, RHO_MET, P_CP1, tallies=True, ntraj=60, nmesh=64,
                                   npercycle=40000, nactive=200, eloss_fix=True)),
             (f'{name}_uo2_maxwell', cp1('UO2', R_UO2, RHO_UO2, P_CP1, tallies=True, nmesh=32,
                                         npercycle=40000, nactive=200, eloss_fix=True, thermal='maxwell',
                                         t_thermal=293.6))]
    elif name == 'B_lwr_hot':
        J = [(f'{name}_p{p:06.3f}', lwr(p)) for p in LWR_PITCHES]
    elif name == 'B_lwr_cold':
        J = [(f'{name}_p{p:06.3f}', lwr(p, rho_w=RHO_COLD, tf='293.6')) for p in LWR_PITCHES]
    elif name == 'B_lwr_hot_fix':
        J = [(f'{name}_p{p:06.3f}', lwr(p, eloss_fix=True)) for p in LWR_PITCHES]
    elif name == 'B_lwr_void':
        for p in [1.26, 1.60, 2.00]:
            for rho in [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]:
                J.append((f'{name}_p{p:05.2f}_rho{rho:4.2f}', lwr(p, rho_w=rho)))
    elif name == 'B_lwr_doppler':
        for p in [1.26, 1.60]:
            for tf in ['293.6', '600', '900', '1200']:
                J.append((f'{name}_p{p:05.2f}_T{tf}', lwr(p, tf=tf, nactive=300)))
    elif name == 'B_jeff15':
        base = dict(mode='keff', geom='rod', moderator='water', fuel='UO2', clad='Zr', tfuel='293.6',
                    tmod='293.6', pitch=1.2, rfuel=0.40, rgap=0.40, rclad=0.45, tallies=False)
        base.update(JEFF15); base.update(CYC_BENCH)
        for th in ['class', 'maxwell']:
            for fix in [False, True]:
                tagn = f'{th}_{"fix" if fix else "cls"}'
                J.append((f'{name}_c1_{tagn}', dict(base, thermal=th, t_thermal=293.6, eloss_fix=fix)))
                J.append((f'{name}_c2_{tagn}', dict(base, thermal=th, t_thermal=293.6, eloss_fix=fix, **JEFF15_VOID)))
    elif name == 'B_lwr_nat':
        J = [(f'{name}_p{p:06.3f}', lwr(p, rho_w=RHO_COLD, tf='293.6', enr=0.00711))
             for p in [1.0, 1.1, 1.26, 1.4, 1.6, 1.8, 2.0, 2.4, 3.0]]
    elif name == 'B_lwr_maxwell':
        J = [(f'{name}_p{p:06.3f}', lwr(p, thermal='maxwell', t_thermal=585.0))
             for p in [1.06, 1.26, 1.46, 1.66, 1.86, 2.06, 2.46]]
    elif name == 'B_cp1_agot':
        J = [(f'{name}_uo2_p{p:07.3f}', cp1('UO2', R_UO2, RHO_UO2, p, c_impurity_mb=IMP_AGOT))
             for p in [14.0, 16.0, 18.0, 19.0, 20.0, P_CP1, 22.0, 23.0, 24.0, 26.0, 28.0, 32.0]]
        J += [(f'{name}_metal_p{p:07.3f}', cp1('Umetal', R_MET, RHO_MET, p, c_impurity_mb=IMP_AGOT))
              for p in [12.0, 14.0, 16.0, 18.0, 19.0, 20.0, P_CP1, 22.0, 23.0, 24.0, 26.0, 28.0]]
    elif name == 'B_cp1_best':                 # most realistic lattice: AGOT-like graphite + Maxwellian + ATAN2
        best = dict(c_impurity_mb=IMP_AGOT, thermal='maxwell', t_thermal=293.6, eloss_fix=True)
        J = [(f'{name}_uo2_p{p:07.3f}', cp1('UO2', R_UO2, RHO_UO2, p, **best))
             for p in [14.0, 16.0, 18.0, 19.0, 20.0, P_CP1, 22.0, 23.0, 24.0, 26.0, 28.0, 32.0]]
        J += [(f'{name}_metal_p{p:07.3f}', cp1('Umetal', R_MET, RHO_MET, p, **best))
              for p in [12.0, 14.0, 16.0, 18.0, 19.0, 20.0, P_CP1, 22.0, 23.0, 24.0, 26.0, 28.0]]
    elif name == 'B_cp1_cal':                  # calibration: extra 1/v absorber in the graphite (best physics)
        for imp in [1.30, 1.70, 2.10]:
            best = dict(c_impurity_mb=imp, thermal='maxwell', t_thermal=293.6, eloss_fix=True)
            J += [(f'{name}_uo2_imp{imp:4.2f}', cp1('UO2', R_UO2, RHO_UO2, P_CP1, **best)),
                  (f'{name}_metal_imp{imp:4.2f}', cp1('Umetal', R_MET, RHO_MET, P_CP1, **best))]
    elif name == 'B_cp1_calscan':              # pitch scan with the calibrated graphite (cp1_cal.json)
        imp = json.loads((OUT / 'cp1_cal.json').read_text())['imp_star']
        best = dict(c_impurity_mb=round(imp, 3), thermal='maxwell', t_thermal=293.6, eloss_fix=True)
        J = [(f'{name}_uo2_p{p:07.3f}', cp1('UO2', R_UO2, RHO_UO2, p, **best))
             for p in [15.0, 16.0, 17.0, 18.0, 19.0, 20.0, P_CP1, 22.0, 23.0, 24.0, 26.0]]
        J += [(f'{name}_metal_p{p:07.3f}', cp1('Umetal', R_MET, RHO_MET, p, **best))
              for p in [14.0, 15.0, 16.0, 17.0, 18.0, 19.0, 20.0, P_CP1, 22.0, 23.0, 24.0]]
    elif name == 'B_cp1_maxwell':
        J = [(f'{name}_uo2', cp1('UO2', R_UO2, RHO_UO2, P_CP1, thermal='maxwell', t_thermal=293.6)),
             (f'{name}_metal', cp1('Umetal', R_MET, RHO_MET, P_CP1, thermal='maxwell', t_thermal=293.6))]
    elif name == 'B_lwr_tallies':
        J = [(f'{name}_hot', lwr(1.26, tallies=True, ntraj=80, nmesh=96, nactive=200, eloss_fix=True)),
             (f'{name}_hot_maxwell', lwr(1.26, tallies=True, nmesh=48, nactive=200, eloss_fix=True,
                                         thermal='maxwell', t_thermal=585.0))]
    else:
        raise SystemExit('unknown study ' + name)
    return [dict(name=n, exe='hq', nml=dict(nml, seed=50000 + 104729 * i + 7 * len(name)))
            for i, (n, nml) in enumerate(J)]

def read_summary(path):
    out = {}
    for l in open(path):
        if '=' not in l or l.startswith('#'):
            continue
        k, v = l.split('=', 1)
        k = k.strip(); v = v.split()
        try:
            out[k] = [float(x) for x in v] if len(v) > 1 else float(v[0])
        except ValueError:
            out[k] = ' '.join(v)
    return out

def collect(prefix):
    rows = {}
    for f in sorted(OUT.glob(prefix + '*_summary.txt')):
        rows[f.name.replace('_summary.txt', '')] = read_summary(f)
    return rows

if __name__ == '__main__':
    jobs = []
    for s in sys.argv[1:]:
        jobs += study_jobs(s)
    runlib.run_jobs(jobs, OUT, skip_done='_summary.txt')
