"""Generate report/numbers.tex: every simulation number quoted in main.tex.

Reads only run outputs and the JSON files written by the figure scripts; missing
inputs produce a red '??' so that nothing silently goes stale.
usage: python3 -I make_numbers.py
"""
import json, math, pathlib, re

ROOT = pathlib.Path(__file__).resolve().parent.parent
RUN = ROOT / 'runs'
OUT = pathlib.Path(__file__).resolve().parent / 'numbers.tex'
M = {}          # macro name -> TeX string
MISSING = []


def jload(rel):
    p = ROOT / rel
    return json.loads(p.read_text()) if p.exists() else None


def summary(path):
    out = {}
    p = ROOT / path
    if not p.exists():
        return None
    for l in open(p):
        if '=' not in l or l.startswith('#'):
            continue
        k, v = l.split('=', 1)
        v = v.split()
        try:
            out[k.strip()] = [float(x) for x in v] if len(v) > 1 else float(v[0])
        except ValueError:
            out[k.strip()] = ' '.join(v)
    return out


def put(name, value, fmt='{:.0f}', unc=None, ufmt=None):
    """Define \\name. With unc: '1.234(5)' style via siunitx-like 'value \\pm unc'."""
    if value is None or (isinstance(value, float) and not math.isfinite(value)):
        M[name] = r'\textcolor{red}{??}'
        MISSING.append(name)
        return
    s = fmt.format(value)
    if unc is not None:
        s = s + r'\pm' + (ufmt or fmt).format(unc)
        s = r'\ensuremath{' + s + '}'
    elif s[:1] in '+-':                 # signed values: a true minus sign also in running text
        s = r'\ensuremath{' + s + '}'
    M[name] = s


def get(d, *keys):
    for k in keys:
        if d is None:
            return None
        if isinstance(d, dict):
            d = d.get(k)
        elif isinstance(d, (list, tuple)) and isinstance(k, int) and k < len(d):
            d = d[k]
        else:
            return None
    return d


def pcm(x):
    return None if x is None else 1e5 * x


R_UO2 = 4.375                 # CP-1 UO2 pseudosphere, equal-volume sphere (runs/make_keff.py)
R_PELLET, R_CLAD = 0.4096, 0.4750   # VERA 17x17 rod (figures/fig_lwr.py)


def main():
    # ---------------------------------------------------------------- ELOSS
    t = (RUN / 'validation' / 'test_eloss.out')
    if t.exists():
        rows = [l.split('|') for l in t.read_text().splitlines()[1:] if l.strip()]
        mu = {int(float(r[0])): [float(x) for x in r[1].split()] for r in rows}
        put('MuClass', mu[12][0], '{:.3f}'); put('MuFix', mu[12][1], '{:.4f}')
        put('MuFixO', mu[16][1], '{:.4f}'); put('MuFixU', mu[238][1], '{:.5f}')
    else:
        for n in ['MuClass', 'MuFix', 'MuFixO', 'MuFixU']:
            put(n, None)
    mod = jload('runs/validation/moderation.json')
    put('SlabOptFix', get(mod, 'slab_opt_D_fix'))
    put('SlabOptClass', get(mod, 'slab_opt_D_class'))
    put('TauInClass', get(mod, 'graphite_tau_false', '1.46', 0))
    put('TauInFix', get(mod, 'graphite_tau_true', '1.46', 0))
    put('TauThClass', get(mod, 'graphite_tau_false', '0.1', 0))
    put('TauThFix', get(mod, 'graphite_tau_true', '0.1', 0))
    put('LtwoC', get(mod, 'graphite_L2_true', 0))

    def migr(name):
        p = RUN / 'migrate' / name
        if not p.exists():
            return {}
        d = {}
        for l in open(p):
            m = re.match(r'\s*tau_to_\s+([\d.E+-]+)\s*=\s*([\d.E+-]+)', l)
            if m:
                d[float(m.group(1))] = float(m.group(2))
            m = re.match(r'\s*L2_thermal\s*=\s*([\d.E+-]+)', l)
            if m:
                d['L2'] = float(m.group(1))
        return d
    wc, wf = migr('water1.00_analytic_fix_false_migrate.txt'), migr('water1.00_analytic_fix_true_migrate.txt')
    put('TauWInClass', wc.get(1.46e-6), '{:.1f}'); put('TauWInFix', wf.get(1.46e-6), '{:.1f}')
    put('LWater', math.sqrt(wf['L2']) if 'L2' in wf else None, '{:.2f}')

    # ---------------------------------------------------------------- nuclear data
    xs = jload('data/validation/xs_checks.json')
    put('XSUfFis', get(xs, 'thermal', 'U235_293.6K', 'fission'), '{:.1f}')
    put('XSUfCap', get(xs, 'thermal', 'U235_293.6K', 'capture'), '{:.1f}')
    put('XSUeCap', get(xs, 'thermal', 'U238_293.6K', 'capture'), '{:.3f}')
    put('RIUe', get(xs, 'resonance_integrals', 'U238_capture'), '{:.1f}')
    put('NptsUe', get(xs, 'files', 'xs_U238_293.6K.dat', 'N'), '{:,}')
    if M.get('NptsUe', '').startswith('\\textcolor') is False:
        M['NptsUe'] = M['NptsUe'].replace(',', '\\,')
    lo, hi = get(xs, 'u238_6p67eV', '293.6K'), get(xs, 'u238_6p67eV', '1200K')
    put('PeakLo', get(lo, 'peak_b'), '{:,.0f}'); put('PeakHi', get(hi, 'peak_b'), '{:,.0f}')
    for n in ['PeakLo', 'PeakHi']:
        M[n] = M[n].replace(',', '\\,')
    put('PeakArea', None if lo is None or hi is None else 100 * abs(hi['area_b_eV'] / lo['area_b_eV'] - 1), '{:.1g}')

    # ---------------------------------------------------------------- Model A
    A = jload('runs/courseA/optima.json')
    put('AoptUO', get(A, 'cp1_uo2', 'Pgood', 'quad_peak'), '{:.1f}')
    put('AoptUOth', get(A, 'cp1_uo2', 'Pth', 'quad_peak'), '{:.1f}')
    put('AoptUOsf', get(A, 'cp1_uo2', 'sf', 'quad_peak'), '{:.1f}')
    put('AoptMet', get(A, 'cp1_metal', 'Pgood', 'quad_peak'), '{:.1f}')
    put('AoptUOfix', get(A, 'cp1_uo2_fix', 'Pgood', 'quad_peak'), '{:.1f}')
    put('AoptMetfix', get(A, 'cp1_metal_fix', 'Pgood', 'quad_peak'), '{:.1f}')
    put('AoptHot', get(A, 'lwr_hot', 'Pgood', 'quad_peak'), '{:.1f}')
    put('AoptCold', get(A, 'lwr_cold', 'Pgood', 'quad_peak'), '{:.1f}')
    put('AoptHotth', get(A, 'lwr_hot', 'Pth', 'quad_peak'), '{:.1f}')
    put('AoptMetsf', get(A, 'cp1_metal', 'sf', 'quad_peak'), '{:.1f}')
    put('AoptHotsf', get(A, 'lwr_hot', 'sf', 'quad_peak'), '{:.1f}')
    put('AoptColdsf', get(A, 'lwr_cold', 'sf', 'quad_peak'), '{:.1f}')
    put('AoptHotfix', get(A, 'lwr_hot_fix', 'Pgood', 'quad_peak'), '{:.1f}')

    # ---------------------------------------------------------------- Model B, CP-1
    B = jload('runs/keff/cp1_optima.json')
    for key, tag in [('B_uo2', 'UO'), ('B_metal', 'Met'), ('B_uo2_fix', 'UOfix'), ('B_metal_fix', 'Metfix'),
                     ('B_uo2_homog', 'UOhom'), ('B_metal_homog', 'Methom')]:
        put(f'Bopt{tag}', get(B, key, 'x_opt'), '{:.1f}')
        put(f'Bopterr{tag}', get(B, key, 'x_opt_err'), '{:.1f}')
        put(f'Bkmax{tag}', get(B, key, 'k_max'), '{:.3f}')
        k20 = get(B, key, 'at_cp1', 'kinf')
        put(f'Bkcp{tag}', get(k20, 0), '{:.3f}')
        put(f'Bkcperr{tag}', get(k20, 1), '{:.3f}')
        for q in ['eta', 'f', 'p', 'eps']:
            put(f'B{q}{tag}', get(B, key, 'at_cp1', q, 0), '{:.3f}')
        kmax, kc = get(B, key, 'k_max'), get(k20, 0)
        put(f'Bloss{tag}', None if kmax is None or kc is None else pcm(kmax - kc), '{:.0f}')
    for src, sfx in [('agot', 'agot'), ('best', 'best'), ('calscan', 'cal')]:
        Bag = jload(f'runs/keff/cp1_{src}.json')
        for key, tag in [('uo2', 'UO' + sfx), ('metal', 'Met' + sfx)]:
            put(f'Bopt{tag}', get(Bag, key, 'x_opt'), '{:.1f}')
            put(f'Bopterr{tag}', get(Bag, key, 'x_opt_err'), '{:.1f}')
            put(f'Bkmax{tag}', get(Bag, key, 'k_max'), '{:.3f}')
            put(f'Bkcp{tag}', get(Bag, key, 'k_cp1'), '{:.3f}')
            for q in ['eta', 'f', 'p', 'eps']:
                put(f'B{q}{tag}', get(Bag, key, 'at_cp1', q, 0), '{:.3f}')
            put(f'Mtwo{tag}', get(Bag, key, 'at_cp1', 'M2_tot', 0), '{:.0f}')
    def ratio(x, ref):
        return None if x is None else x / ref
    put('RatioBUO', ratio(get(B, 'B_uo2', 'x_opt'), 20.955), '{:.2f}')
    put('PctOptUO', None if get(B, 'B_uo2', 'x_opt') is None else 100 * abs(1 - get(B, 'B_uo2', 'x_opt') / 20.955), '{:.0f}')
    put('RatioBMet', ratio(get(B, 'B_metal', 'x_opt'), 20.955), '{:.2f}')
    put('PctOptMet', None if get(B, 'B_metal', 'x_opt') is None else 100 * abs(1 - get(B, 'B_metal', 'x_opt') / 20.955), '{:.0f}')
    put('RatioBUObest', ratio(get(jload('runs/keff/cp1_best.json'), 'uo2', 'x_opt'), 20.955), '{:.2f}')
    put('RatioBMetbest', ratio(get(jload('runs/keff/cp1_best.json'), 'metal', 'x_opt'), 20.955), '{:.2f}')
    put('RatioBUOcal', ratio(get(jload('runs/keff/cp1_calscan.json'), 'uo2', 'x_opt'), 20.955), '{:.2f}')
    put('RatioBMetcal', ratio(get(jload('runs/keff/cp1_calscan.json'), 'metal', 'x_opt'), 20.955), '{:.2f}')
    # reactivity given up at the CP-1 pitch relative to the calibrated maximum (percent of k_max)
    CSj = jload('runs/keff/cp1_calscan.json')
    for fuel, tag in [('uo2', 'UO'), ('metal', 'Met')]:
        km, kc = get(CSj, fuel, 'k_max'), get(CSj, fuel, 'k_cp1')
        put(f'Loss{tag}cal', None if None in (km, kc) else 100 * (1 - kc / km), '{:.1f}')
    put('RatioAUO', ratio(get(A, 'cp1_uo2', 'Pgood', 'quad_peak'), 20.955), '{:.1f}')
    put('RatioSlab', ratio(get(mod, 'slab_opt_D_class'), 20.955), '{:.1f}')
    put('BpfOptUO', get(B, 'B_uo2', 'pf_opt'), '{:.1f}')
    # the excess over CP-1's spacing (abstract and Sec. IV A use the ratio, this is ratio - 1)
    aA, aS = get(A, 'cp1_uo2', 'Pgood', 'quad_peak'), get(mod, 'slab_opt_D_class')
    put('ExcessSlabPct', None if aS is None else 100 * (aS / 20.955 - 1), '{:.0f}')
    put('ExcessAPct', None if aA is None else 100 * (aA / 20.955 - 1), '{:.0f}')
    # the assignment's D read as the graphite between lump surfaces, a - 2r (r = 4.375 cm UO2 lump)
    gap = 20.955 - 2 * R_UO2
    put('GapCP', gap, '{:.1f}')
    put('GapRatioSlab', None if aS is None else aS / gap, '{:.1f}')
    put('GapRatioA', None if aA is None else (aA - 2 * R_UO2) / gap, '{:.1f}')
    bo_ = get(B, 'B_uo2', 'x_opt')
    put('GapPctB', None if bo_ is None else 100 * abs(1 - (bo_ - 2 * R_UO2) / gap), '{:.0f}')
    # Fermi's L^2 = tau + L^2_th. Our tau_th stops at the Cd cutoff (0.625 eV) and L2_th starts below
    # 0.1 eV; the slowing down in between is taken from pure graphite (ATAN2), about 25 cm^2
    ac = get(jload('runs/keff/cp1_calscan.json'), 'uo2', 'at_cp1')
    tg = get(mod, 'graphite_tau_true')
    seg = None if tg is None else tg['0.1'][0] - tg['0.625'][0]
    put('TauLUOcal', None if ac is None or seg is None else round(ac['tau_th'][0] + ac['L2_th'][0] + seg, -1),
        '{:.0f}')
    # migration area and ages in the CP-1 lattice (tally runs: ATAN2 kinematics, class thermal)
    for fuel, tag in [('uo2', 'UO'), ('metal', 'Met')]:
        s = summary(f'runs/keff/B_cp1_tallies_{fuel}_summary.txt')
        put(f'MtwoCP{tag}', get(s, 'M2_tot', 0), '{:.0f}')
        put(f'TauCP{tag}', get(s, 'tau_th', 0), '{:.0f}')
        put(f'LtwoCP{tag}', get(s, 'L2_th', 0), '{:.0f}')
        put(f'kTal{tag}', get(s, 'kinf', 0), '{:.3f}')
    for key, tag in [('B_uo2', 'UO'), ('B_metal', 'Met')]:
        put(f'MtwoCls{tag}', get(B, key, 'at_cp1', 'M2_tot', 0), '{:.0f}')
    # class thermal convention (0.02 eV) against Maxwellian thermal energies, like for like: tally runs at
    # 20.955 cm, class carbon, ATAN2, differing only in the thermal option
    t0 = summary('runs/keff/B_cp1_tallies_uo2_summary.txt')
    t1 = summary('runs/keff/B_cp1_tallies_uo2_maxwell_summary.txt')
    ok = t0 is not None and t1 is not None
    put('EtaShift', 100 * (t0['eta'][0] / t1['eta'][0] - 1) if ok else None, '{:.1f}')
    put('FShift', 100 * (1 - t0['f'][0] / t1['f'][0]) if ok else None, '{:.1f}')
    put('KShift', 100 * (t0['kinf'][0] / t1['kinf'][0] - 1) if ok else None, '{:.1f}')
    # optimum with graphite calibrated to Fermi's k_inf, as a distance from the CP-1 pitch
    xc = get(jload('runs/keff/cp1_calscan.json'), 'uo2', 'x_opt')
    put('PctOptUOcal', None if xc is None else 100 * abs(1 - xc / 20.955), '{:.0f}')
    # homogenized lattice: the cubic over the whole range overshoots the points; quote the best point
    put('BkrawUOhom', get(B, 'B_uo2_homog', 'raw_max'), '{:.3f}')
    put('BxrawUOhom', get(B, 'B_uo2_homog', 'raw_argmax'), '{:.0f}')
    for fuel, tag in [('uo2', 'UOmax'), ('metal', 'Metmax')]:
        s = summary(f'runs/keff/B_cp1_maxwell_{fuel}_summary.txt')
        put(f'Bkcp{tag}', get(s, 'kinf', 0), '{:.3f}')

    # ---------------------------------------------------------------- pile
    P = jload('runs/pile/pile_results.json')
    put('LcritFix', get(P, 'P_build', 'crossing', 'L_crit'), '{:.1f}')
    put('LcritFixErr', get(P, 'P_build', 'crossing', 'err'), '{:.1f}')
    put('kFixFiftySeven', get(P, 'P_build', 'crossing', 'k57'), '{:.3f}')
    put('LcritAgot', get(P, 'P_build_agot', 'crossing', 'L_crit'), '{:.1f}')
    put('LcritBest', get(P, 'P_best', 'crossing', 'L_crit'), '{:.1f}')
    put('LcritBestErr', get(P, 'P_best', 'crossing', 'err'), '{:.1f}')
    put('kBestFiftySeven', get(P, 'P_best', 'crossing', 'k57'), '{:.3f}')
    put('LcritCls', get(P, 'P_build_cls', 'crossing', 'L_crit'), '{:.1f}')
    put('LcritCal', get(P, 'P_cal', 'crossing', 'L_crit'), '{:.1f}')
    put('LcritCalErr', get(P, 'P_cal', 'crossing', 'err'), '{:.1f}')
    put('kCalFiftySeven', get(P, 'P_cal', 'crossing', 'k57'), '{:.4f}')
    cal = jload('runs/keff/cp1_cal.json')
    put('ImpCal', get(cal, 'imp_star'), '{:.2f}')
    put('SigClass', get(cal, 'sigma_avg_class'), '{:.2f}')
    put('SigAgot', get(cal, 'sigma_avg_agot'), '{:.2f}')
    put('SigCal', get(cal, 'sigma_avg_star'), '{:.2f}')
    put('kCalMetal', get(cal, 'k_metal_star'), '{:.3f}')
    # the calibrated pile does not reach k = 1: slope over the last layers built (51-57)
    sl = get(P, 'P_cal', 'end_slope', 'slope')
    put('dkdLayer', pcm(sl), '{:.0f}')
    put('dkdLayerErr', pcm(get(P, 'P_cal', 'end_slope', 'err')), '{:.0f}')
    put('LcritOnePct', get(P, 'P_cal', 'L_crit_plus1pct'), '{:.0f}')
    Bf = jload('runs/keff/cp1_optima.json')
    kfx = get(Bf, 'B_uo2_fix', 'at_cp1', 'kinf', 0)
    put('ExcessClassPct', None if kfx is None else 100 * (kfx / 1.039 - 1), '{:.0f}')
    mp = get(P, 'map') or {}
    put('MapPeakLayer', mp.get('peak_layer'), '{:.0f}')
    put('ImpMetal', None if 'imp_metal' not in mp else 100 * mp['imp_metal'], '{:.0f}')
    put('VolMetal', None if 'vol_metal' not in mp else 100 * mp['vol_metal'], '{:.0f}')
    put('ImpTop', None if 'imp_top' not in mp else 100 * mp['imp_top'], '{:.0f}')
    put('VolTop', None if 'vol_top' not in mp else 100 * mp['vol_top'], '{:.0f}')
    for name, tag in [('P_build_L57', 'FiftySeven'), ('P_variants_allUO2_L57', 'NoMetal'),
                      ('P_variants_maxwell_L57', 'MaxFiftySeven'), ('P_variants_sphere_L75', 'Sphere'),
                      ('P_variants_sphere_L57', 'SphereFiftySeven'), ('P_best_L57', 'BestL'),
                      ('P_build_agot_L57', 'AgotFiftySeven'), ('P_build_cls_L57', 'ClsFiftySeven'),
                      ('P_cal_L57', 'CalL'), ('P_variants_plan_L75', 'Plan'),
                      ('P_variants_planbest_L75', 'PlanCal'), ('P_variants_allUO2cal_L57', 'NoMetalCal')]:
        s = summary(f'runs/pile/{name}_summary.txt')
        put(f'k{tag}', get(s, 'kinf', 0), '{:.4f}')
        put(f'ek{tag}', get(s, 'kinf', 1), '{:.4f}')
        put(f'leak{tag}', None if s is None else 100 * s['leak'][0], '{:.1f}')
    s = summary('runs/pile/P_build_L57_summary.txt')
    put('MtwoPile', get(s, 'M2_tot', 0), '{:.0f}'); put('TauPile', get(s, 'tau_th', 0), '{:.0f}')
    put('LtwoPile', get(s, 'L2_th', 0), '{:.0f}')
    s = summary('runs/pile/P_variants_sphere_L75_summary.txt')
    put('LumpsSphere', None if s is None else sum(s['pile_cells']), '{:.0f}')
    def kk(name):
        s = summary(f'runs/pile/{name}_summary.txt')
        return None if s is None else s['kinf'][0]
    def diff(a, b):
        return None if a is None or b is None else pcm(a - b)
    kc57, knm, kpl = kk('P_cal_L57'), kk('P_variants_allUO2cal_L57'), kk('P_variants_planbest_L75')
    put('dkMetal', diff(kc57, knm), '{:.0f}')
    put('dkPlan', diff(kpl, kc57), '{:.0f}')
    # gap of the calibrated 57-layer pile to the measured 1.0006, and the metal-lattice k_inf that
    # would close it if the computed metal worth scales with (k_metal - k_oxide)
    put('CalGapPct', None if kc57 is None else 100 * (1.0006 - kc57), '{:.2f}')
    CS = jload('runs/keff/cp1_calscan.json')
    kmo, kuo = get(CS, 'metal', 'k_cp1'), get(CS, 'uo2', 'k_cp1')
    # Fermi (1952, p. 540-541): the exponential-pile k were probably 0.003-0.004 too low.
    # First-order effect of raising every k_inf by 0.0035 (k_eff scales with k_inf)
    put('kCalCorr', None if kc57 is None else kc57 * (1 + 0.0035 / 1.039), '{:.3f}')
    imp = mp.get('imp_metal')
    put('dkMetalPert', None if None in (imp, kmo, kuo) else pcm((kmo - kuo) / kuo * imp), '{:.0f}')
    # the calibration is fitted to the oxide lattice only; the metal lattice then falls short of Fermi's
    # 1.067. First-order worth of that deficit in the pile (metal statistical weight imp_metal), and k_eff
    # after both corrections (Fermi's +0.0035 everywhere, metal raised to 1.067 + 0.0035)
    kms = get(cal, 'k_metal_star')
    put('MetalDefCal', None if kms is None else 1.067 - kms, '{:.3f}')
    put('dkMetalDef', None if None in (imp, kms) else round(pcm(imp * (1.067 - kms) / kms), -1), '{:.0f}')
    put('kCalBoth', None if None in (imp, kms, kc57) else
        kc57 * (1 + (1 - imp) * 0.0035 / 1.039 + imp * (1.067 + 0.0035 - kms) / kms), '{:.3f}')
    # the first-order weight underestimates the directly computed metal worth (dkMetal vs dkMetalPert);
    # the same scaling applied to the metal term gives the upper end of the estimate
    if None not in (imp, kms, kc57, kmo, kuo, knm):
        fsc = (kc57 - knm) / (imp * (kmo - kuo) / kuo)
        put('MetalWorthRatio', 1 / fsc, '{:.2f}')
        put('dkMetalDefSc', round(pcm(fsc * imp * (1.067 - kms) / kms), -1), '{:.0f}')
        put('kCalBothSc', kc57 * (1 + (1 - imp) * 0.0035 / 1.039 + fsc * imp * (1.067 + 0.0035 - kms) / kms),
            '{:.3f}')
    else:
        for n in ['MetalWorthRatio', 'dkMetalDefSc', 'kCalBothSc']:
            put(n, None)
    sl = get(P, 'P_cal', 'end_slope', 'slope')
    put('LayersMetal', None if sl in (None, 0) or knm is None or kc57 is None else (kc57 - knm) / sl, '{:.0f}')
    s = summary('runs/pile/P_variants_plan_L75_summary.txt')
    s57 = summary('runs/pile/P_build_L57_summary.txt')
    put('LumpsPlan', None if s is None else sum(s['pile_cells']), '{:,.0f}')
    M['LumpsPlan'] = M['LumpsPlan'].replace(',', '\\,')
    put('LumpsPlanExtra', None if s is None or s57 is None else sum(s['pile_cells']) - sum(s57['pile_cells']),
        '{:,.0f}')
    M['LumpsPlanExtra'] = M['LumpsPlanExtra'].replace(',', '\\,')

    # ---------------------------------------------------------------- Model B, LWR
    W = jload('runs/keff/lwr_optima.json')
    for key, tag in [('B_lwr_hot', 'Hot'), ('B_lwr_cold', 'Cold'), ('B_lwr_hot_fix', 'Hotfix'), ('B_lwr_nat', 'Nat'),
                     ('B_lwr_maxwell', 'Max')]:
        put(f'Wopt{tag}', get(W, key, 'x_opt'), '{:.2f}')
        put(f'Wopterr{tag}', get(W, key, 'x_opt_err'), '{:.2f}')
        # coarse scans (chi2/dof > 3: the cubic does not follow the points): quote the best point
        kfit, chi = get(W, key, 'k_max'), get(W, key, 'chi2_dof')
        put(f'Wkmax{tag}', get(W, key, 'raw_max') if chi is not None and chi > 3 else kfit,
            '{:.2f}' if chi is not None and chi > 3 else '{:.3f}')
        put(f'WHUopt{tag}', get(W, key, 'HU_opt'), '{:.1f}')
        put(f'WHUpwr{tag}', get(W, key, 'HU_pwr'), '{:.1f}')
        put(f'Wkpwr{tag}', get(W, key, 'at_pwr', 'kinf', 0), '{:.3f}')
        put(f'Wloss{tag}', pcm(get(W, key, 'dk_to_opt')), '{:.0f}')
        for q in ['eta', 'f', 'p', 'eps']:
            put(f'W{q}{tag}', get(W, key, 'at_pwr', q, 0), '{:.3f}')
    put('RatioWHot', None if get(W, 'B_lwr_hot', 'x_opt') is None else get(W, 'B_lwr_hot', 'x_opt') / 1.26, '{:.2f}')
    put('RatioWCold', None if get(W, 'B_lwr_cold', 'x_opt') is None else get(W, 'B_lwr_cold', 'x_opt') / 1.26, '{:.2f}')
    put('RatioWHotA', None if get(A, 'lwr_hot', 'Pgood', 'quad_peak') is None
        else get(A, 'lwr_hot', 'Pgood', 'quad_peak') / 1.26, '{:.1f}')
    for p, tag in [('1.26', 'A'), ('1.60', 'B'), ('2.00', 'C')]:
        put(f'Wvoid{tag}', get(W, 'void', p, 'dk_drho_at_0p70'), '{:+.2f}')
    put('WdopMost', get(W, 'doppler', '1.26', 'mosteller_pcm_per_K'), '{:.2f}')
    put('WdopMostErr', get(W, 'doppler', '1.26', 'mosteller_err'), '{:.2f}')
    eh = get(W, 'B_lwr_hot', 'at_pwr', 'eps', 0)
    put('WfracEpiHot', None if eh is None else 100 * (1 - 1 / eh), '{:.0f}')
    ec = get(B, 'B_uo2', 'at_cp1', 'eps', 0)
    put('WfracEpiCP', None if ec is None else 100 * (1 - 1 / ec), '{:.0f}')
    bo, wo = get(B, 'B_uo2', 'x_opt'), get(W, 'B_lwr_hot', 'x_opt')
    put('RatioOpt', None if bo is None or wo is None else bo / wo, '{:.1f}')
    km, kp = get(W, 'B_lwr_hot', 'k_max'), get(W, 'B_lwr_hot', 'at_pwr', 'kinf', 0)
    put('WdkLossHot', None if None in (km, kp) else km - kp, '{:.3f}')
    put('WrhoLossHot', None if None in (km, kp) else round(pcm(1 / kp - 1 / km), -2), '{:.0f}')
    # why the pitch ratio is so large: thinner fuel (and 2-D rods) versus the properties of water.
    # Moderator volume per fuel volume at the two optima, and the rod pitch that would hold CP-1's ratio
    if bo is not None and wo is not None:
        vl = 4 / 3 * math.pi * R_UO2 ** 3
        vm_cp = (bo ** 3 - vl) / vl
        vf, vc = math.pi * R_PELLET ** 2, math.pi * R_CLAD ** 2
        vm_w = (wo ** 2 - vc) / vf
        a_eq = math.sqrt(vm_cp * vf + vc)
        put('RatioRadius', R_UO2 / R_PELLET, '{:.0f}')
        put('VmVfCP', vm_cp, '{:.0f}'); put('VmVfW', vm_w, '{:.1f}')
        put('PitchEquiv', a_eq, '{:.1f}'); put('RatioGeom', bo / a_eq, '{:.1f}'); put('RatioWater', a_eq / wo, '{:.1f}')
    else:
        for n in ['RatioRadius', 'VmVfCP', 'VmVfW', 'PitchEquiv', 'RatioGeom', 'RatioWater']:
            put(n, None)
    for p, tag in [('1.26', 'A'), ('1.60', 'B')]:
        put(f'Wdop{tag}', get(W, 'doppler', p, 'alpha_pcm_per_K_900'), '{:.1f}')
        put(f'Wdefect{tag}', get(W, 'doppler', p, 'defect_pcm_293_1200'), '{:.0f}')

    # ---------------------------------------------------------------- JEFF-15
    for th in ['class', 'maxwell']:
        for fx in ['cls', 'fix']:
            s1 = summary(f'runs/keff/B_jeff15_c1_{th}_{fx}_summary.txt')
            s2 = summary(f'runs/keff/B_jeff15_c2_{th}_{fx}_summary.txt')
            tag = {'class': 'C', 'maxwell': 'M'}[th] + {'cls': 'c', 'fix': 'f'}[fx]
            put(f'Jk{tag}', get(s1, 'kinf', 0), '{:.4f}'); put(f'Jek{tag}', get(s1, 'kinf', 1), '{:.4f}')
            put(f'Jkv{tag}', get(s2, 'kinf', 0), '{:.4f}')
            if s1 and s2:
                k1, k2 = s1['kinf'][0], s2['kinf'][0]
                e = math.hypot(s1['kinf'][1], s2['kinf'][1])
                put(f'Jdk{tag}', pcm(k2 - k1), '{:.0f}'); put(f'Jedk{tag}', pcm(e), '{:.0f}')
                put(f'Jbias{tag}', pcm(k1 - 1.38979), '{:+.0f}')
            else:
                for n in ['Jdk', 'Jedk', 'Jbias']:
                    put(f'{n}{tag}', None)

    bj = [abs(k - 1.38979) for k in [get(summary(f'runs/keff/B_jeff15_c1_{t}_{x}_summary.txt'), 'kinf', 0)
                                    for t in ['class', 'maxwell'] for x in ['cls', 'fix']] if k is not None]
    put('JbiasMaxPct', max(bj) / 1.38979 * 100 if len(bj) == 4 else None, '{:.2f}')
    jc = get(summary('runs/keff/B_jeff15_c1_class_cls_summary.txt'), 'kinf', 0)
    jm = get(summary('runs/keff/B_jeff15_c1_maxwell_cls_summary.txt'), 'kinf', 0)
    put('JthermDiff', None if None in (jc, jm) else round(pcm(jc - jm), -1), '{:.0f}')

    tr = jload('runs/keff/traj_stats.json')
    put('NcollC', get(tr, 'graphite (CP-1)', 'median_coll_to_thermal'), '{:.0f}')
    put('NcollW', get(tr, 'water (PWR)', 'median_coll_to_thermal'), '{:.0f}')

    with open(OUT, 'w') as f:
        f.write('% generated by make_numbers.py -- do not edit\n')
        for k in sorted(M):
            f.write(f'\\newcommand{{\\{k}}}{{{M[k]}}}\n')
    print(f'{len(M)} macros written, {len(MISSING)} missing')
    if MISSING:
        print('missing:', ' '.join(MISSING))


if __name__ == '__main__':
    main()
