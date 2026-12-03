"""Small helper library to generate lattice.f90 namelists and run them in parallel.

Usage pattern (see make_*.py):  jobs = [...]; run_jobs(jobs, ncpu)
Each job = dict(name=..., exe='hq'|'class', nml={...}); outputs go to runs/<study>/.
Pure standard library (run with python3 -I).
"""
import os, subprocess, concurrent.futures as cf, pathlib, time

ROOT = pathlib.Path(__file__).resolve().parent.parent          # Claude/
PROJ = ROOT.parent                                              # Project5/
EXE = {'hq': ROOT / 'code' / 'lattice_hq', 'class': ROOT / 'code' / 'lattice_class'}
U235 = PROJ / 'u235fission.in'
XSDIR = ROOT / 'data' / 'xs'


def fmt(v):
    if isinstance(v, bool):
        return '.true.' if v else '.false.'
    if isinstance(v, str):
        return "'" + v + "'"
    if isinstance(v, (list, tuple)):
        return ', '.join(fmt(x) for x in v)
    if isinstance(v, float):
        return repr(v)
    return str(v)


def write_nml(path, d):
    lines = ['&run'] + [f' {k} = {fmt(v)}' for k, v in d.items()] + ['/']
    pathlib.Path(path).write_text('\n'.join(lines) + '\n')


def run_one(job, outdir):
    outdir = pathlib.Path(outdir)
    nml = dict(job['nml'])
    nml.setdefault('u235file', str(U235))
    nml.setdefault('datadir', str(XSDIR))
    nml['outprefix'] = job['name']
    nmlpath = outdir / (job['name'] + '.nml')
    write_nml(nmlpath, nml)
    t0 = time.time()
    with open(outdir / (job['name'] + '.log'), 'w') as log:
        r = subprocess.run([str(EXE[job.get('exe', 'hq')]), nmlpath.name], cwd=outdir,
                           stdout=log, stderr=subprocess.STDOUT)
    return job['name'], r.returncode, time.time() - t0


def run_jobs(jobs, outdir, ncpu=None, skip_done=None):
    outdir = pathlib.Path(outdir); outdir.mkdir(parents=True, exist_ok=True)
    ncpu = ncpu or int(os.environ.get("NCPU", max(1, (os.cpu_count() or 2) - 2)))
    if skip_done:
        jobs = [j for j in jobs if not (outdir / (j['name'] + skip_done)).exists()]
    print(f'{len(jobs)} jobs on {ncpu} cores -> {outdir}', flush=True)
    bad = []
    with cf.ThreadPoolExecutor(max_workers=ncpu) as ex:
        for name, rc, dt in ex.map(lambda j: run_one(j, outdir), jobs):
            print(f'  {name:40s} rc={rc} {dt:7.1f}s', flush=True)
            if rc != 0:
                bad.append(name)
    if bad:
        print('FAILED:', bad)
    return bad
