"""CP-1 as built: k_eff of the finite pile, layer by layer (Model B physics).

The pile model (mc_geom, pile_shape = 'cp1') follows Fermi, Am. J. Phys. 20, 536 (1952):
  * graphite body = the planned 13-ft-radius sphere resting on the floor, cut by the
    24 ft 2 in cube and, above layer 41, by the as-built flattened top (half-widths
    12.1, 11.7, 9.3, 6.8 ft at layers 41, 44.5, 51, 55.5; Fig. 1 of the paper);
  * 4 1/8-in layers; lumps in every other layer on the 8 1/4-in cubic lattice;
  * a lump is loaded where the cell centre lies inside the body shrunk by a 10-cm
    skin of dead graphite (19,476 lumps at 57 layers vs 19,480 recorded);
  * 2,060 cast-metal lumps (6.0 lb, 18 g/cc) fill a central sphere of 165 cm
    radius, the rest are 2,140-g UO2 pseudospheres (6.1 g/cc);
  * natural uranium, 293.6 K, graphite 1.62 g/cc, no reflector, no structure.

Run:  python3 -I make_pile.py study1 [study2 ...]     (NCPU env var = parallel jobs)
Outputs: runs/pile/<job>_summary.txt (+ _pilemap.txt for the tally run).
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import runlib
from make_keff import R_UO2, RHO_UO2, R_MET, RHO_MET, RHO_C, P_CP1, IMP_AGOT

OUT = pathlib.Path(__file__).resolve().parent / 'pile'

H = 10.4775                      # 4 1/8 in layer
ZBOT = -15.71625                 # floor: bottom of the first layer (lump layers centred at z = 2Hk)
FT = 30.48
PROFILE = dict(prof_n=4, prof_z=[ZBOT + l * H for l in (41.0, 44.5, 51.0, 55.5)],
               prof_r=[r * FT for r in (12.1, 11.7, 9.3, 6.8)])
FERMI_LAYERS = [15, 19, 23, 25, 29, 33, 36, 41, 45, 47, 51, 54, 57]
NEAR = [53, 55, 56, 58, 60]

CYC_P = dict(npercycle=20000, ninactive=60, nactive=150)


def pile(layers, **kw):
    d = dict(mode='keff', geom='sphere', moderator='graphite', fuel='UO2', rfuel=R_UO2, rho_fuel=RHO_UO2,
             rho_mod=RHO_C, enrich=0.00711, tfuel='293.6', pitch=P_CP1, tallies=False,
             pile=True, pile_shape='cp1', pile_zbot=ZBOT, pile_layers=layers, pile_skin=10.0,
             pile_rmetal=165.0, pile_mz=ZBOT + 309.0, rmetal_lump=R_MET, rho_metal=RHO_MET,
             eloss_fix=True)
    d.update(PROFILE); d.update(CYC_P); d.update(kw)
    return d


def CAL_IMP():
    import json
    return json.loads((OUT.parent / 'keff' / 'cp1_cal.json').read_text())['imp_star']


def study_jobs(name):
    J = []
    if name == 'P_build':                      # the approach to critical, corrected ELOSS
        J = [(f'{name}_L{L:02d}', pile(L)) for L in FERMI_LAYERS + NEAR]
    elif name == 'P_build_agot':               # same with AGOT-like graphite absorption
        J = [(f'{name}_L{L:02d}', pile(L, c_impurity_mb=IMP_AGOT)) for L in [41, 47, 51, 54, 57, 60, 63]]
    elif name == 'P_build_cls':                # class ELOSS (direction-folding bug kept)
        J = [(f'{name}_L{L:02d}', pile(L, eloss_fix=False)) for L in [29, 41, 51, 57, 63]]
    elif name == 'P_build_cls_more':           # extra layers around its k = 1 crossing
        J = [(f'P_build_cls_L{L:02d}', pile(L, eloss_fix=False)) for L in [44, 46, 48]]
    elif name == 'P_best':                     # most realistic: ATAN2 + AGOT-like graphite + Maxwellian thermal
        J = [(f'{name}_L{L:02d}', pile(L, c_impurity_mb=IMP_AGOT, thermal='maxwell', t_thermal=293.6))
             for L in [47, 51, 54, 57, 60, 63, 66]]
    elif name == 'P_cal':                      # best physics + extra graphite absorption calibrated so that the
        import json                            # infinite UO2 lattice reproduces Fermi's k = 1.039 (B_cp1_cal)
        imp = json.loads((OUT.parent / 'keff' / 'cp1_cal.json').read_text())['imp_star']
        J = [(f'{name}_L{L:02d}', pile(L, c_impurity_mb=imp, thermal='maxwell', t_thermal=293.6))
             for L in [41, 45, 47, 51, 53, 55, 57, 59, 61]]
    elif name == 'P_cal_early':                # the same model at Fermi's earlier measurement layers
        import json
        imp = json.loads((OUT.parent / 'keff' / 'cp1_cal.json').read_text())['imp_star']
        J = [(f'P_cal_L{L:02d}', pile(L, c_impurity_mb=imp, thermal='maxwell', t_thermal=293.6))
             for L in [19, 25, 29, 33, 36, 54]]
    elif name == 'P_plan':                     # the original plan: 13-ft sphere, 75 layers, 1 ft of dead graphite
                                               # (pile_skin acts at the sides only, so the lattice is a little larger
                                               # than Fermi's 12-ft sphere of about 22,300 cells)
        J = [(f'P_variants_plan_L75', pile(75, prof_n=0, pile_skin=30.48)),
             (f'P_variants_planbest_L75', pile(75, prof_n=0, pile_skin=30.48, c_impurity_mb=CAL_IMP(),
                                              thermal='maxwell', t_thermal=293.6)),
             (f'P_variants_allUO2cal_L57', pile(57, pile_rmetal=0.0, c_impurity_mb=CAL_IMP(),
                                               thermal='maxwell', t_thermal=293.6))]
    elif name == 'P_map':                      # flux map of the as-built pile
        J = [(f'{name}_L57', pile(57, tallies=True, nmesh=8, npercycle=40000, nactive=200))]
    elif name == 'P_variants':                 # what-ifs at the as-built height
        J = [(f'{name}_allUO2_L57', pile(57, pile_rmetal=0.0)),            # no metal lumps at all
             (f'{name}_maxwell_L57', pile(57, thermal='maxwell', t_thermal=293.6)),
             (f'{name}_sphere_L75', pile(75, prof_n=0)),                    # the planned 13-ft sphere
             (f'{name}_sphere_L57', pile(57, prof_n=0))]                    # sphere truncated at 57
    else:
        raise SystemExit('unknown study ' + name)
    return [dict(name=n, exe='hq', nml=dict(nml, seed=90001 + 7919 * i + 13 * len(name)))
            for i, (n, nml) in enumerate(J)]


if __name__ == '__main__':
    jobs = []
    for s in sys.argv[1:]:
        jobs += study_jobs(s)
    runlib.run_jobs(jobs, OUT, skip_done='_summary.txt')
