"""MODEL A (course model) production scans: black lumps in a periodic lattice.

Every pitch is an independent job (own seed) so the scan parallelises;
results are merged into runs/courseA/<study>.txt afterwards.
Run:  python3 -I make_courseA.py [study ...]
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import runlib

OUT = pathlib.Path(__file__).resolve().parent / 'courseA'

def frange(a, b, s):
    n = int(round((b - a) / s)) + 1
    return [round(a + i * s, 6) for i in range(n)]

R_UO2 = 4.375      # cm, 2140 g UO2 pseudo-sphere at 6.1 g/cc (Fermi 1952)
R_MET = 3.296      # cm, 2.7 kg metal lump at 18 g/cc, equal-volume sphere
R_ROD = 0.475      # cm, PWR 17x17 fuel-rod outer radius (OD 9.50 mm)

def graphite_pitches(r):
    p0 = round(2 * r + 0.25, 2)
    return frange(p0, 60.0, 0.5) + frange(61.0, 100.0, 1.0)

def water_pitches():
    return frange(1.0, 4.0, 0.05) + frange(4.25, 8.0, 0.25)

STUDIES = {
    # name: (lump radius, geom, moderator, rho, eloss_fix, lambert, exe, nhist, pitches, extra)
    'cp1_uo2':        (R_UO2, 'sphere', 'graphite', 1.62, False, False, 'hq', 200000, None, {}),
    'cp1_uo2_fix':    (R_UO2, 'sphere', 'graphite', 1.62, True,  False, 'hq', 200000, None, {}),
    'cp1_metal':      (R_MET, 'sphere', 'graphite', 1.62, False, False, 'hq', 200000, None, {}),
    'cp1_metal_fix':  (R_MET, 'sphere', 'graphite', 1.62, True,  False, 'hq', 200000, None, {}),
    'cp1_uo2_lambert':(R_UO2, 'sphere', 'graphite', 1.62, False, True,  'hq', 200000, None, {}),
    'cp1_uo2_classrng':(R_UO2, 'sphere', 'graphite', 1.62, False, False, 'class', 50000,
                        frange(10.0, 80.0, 2.0), {}),
    'lwr_hot':        (R_ROD, 'rod', 'water', 0.70, False, False, 'hq', 200000, 'water', {}),
    'lwr_cold':       (R_ROD, 'rod', 'water', 1.00, False, False, 'hq', 200000, 'water', {}),
    'lwr_hot_fix':    (R_ROD, 'rod', 'water', 0.70, True,  False, 'hq', 200000, 'water', {}),
}

def jobs_for(study, seed0):
    r, geom, mod, rho, fix, lam, exe, nh, pl, extra = STUDIES[study]
    if pl is None:
        pl = graphite_pitches(r)
    elif pl == 'water':
        pl = water_pitches()
    jobs = []
    for i, p in enumerate(pl):
        nml = dict(mode='course', geom=geom, moderator=mod, pitch_list=[float(p)], rfuel=r,
                   rho_mod=rho, eloss_fix=fix, lambert=lam, nhist=nh, seed=seed0 + 7919 * i)
        nml.update(extra)
        jobs.append(dict(name=f'{study}_p{p:08.3f}', exe=exe, nml=nml))
    return jobs

def merge(study):
    files = sorted(OUT.glob(f'{study}_p*_course.txt'))
    header, rows = None, []
    for f in files:
        lines = f.read_text().splitlines()
        header = [l for l in lines if l.startswith('#')]
        rows += [l for l in lines if l.strip() and not l.startswith('#')]
    rows.sort(key=lambda l: float(l.split()[0]))
    (OUT / f'{study}.txt').write_text('\n'.join(header + rows) + '\n')
    hs = sorted(OUT.glob(f'{study}_p*_hitspec.txt'))
    hrows = []
    for f in hs:
        hrows += [l for l in f.read_text().splitlines() if l.strip() and not l.startswith('#')]
    (OUT / f'{study}_hitspec.txt').write_text(
        '# pitch log10Elo log10Ehi counts\n' + '\n'.join(hrows) + '\n')
    return len(rows)

if __name__ == '__main__':
    studies = sys.argv[1:] or list(STUDIES)
    jobs = []
    for k, s in enumerate(studies):
        jobs += jobs_for(s, 1000 + 100000 * k)
    runlib.run_jobs(jobs, OUT, skip_done='_course.txt')
    for s in studies:
        print(s, merge(s), 'rows')
