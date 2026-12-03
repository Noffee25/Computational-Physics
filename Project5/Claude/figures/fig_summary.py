"""Summary: predicted optimal spacing / actual spacing, model by model.

CP-1 (actual 20.955 cm) and the 17x17 PWR (actual 1.26 cm). Reads
runs/validation/moderation.json, runs/courseA/optima.json, runs/keff/cp1_optima.json
and runs/keff/lwr_optima.json; writes figures/summary.{pdf,png} and
runs/summary_optima.json.
"""
import sys, json, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import style
from style import BLUE, RED, GREEN, AMBER, MAGENTA, GREY, INK
import matplotlib.pyplot as plt

ROOT = pathlib.Path(__file__).resolve().parent.parent
RUN = ROOT / 'runs'
P_CP1, P_PWR = 20.955, 1.26


def jload(p):
    p = RUN / p
    return json.loads(p.read_text()) if p.exists() else {}


def main():
    style.setup()
    val = jload('validation/moderation.json')
    A = jload('courseA/optima.json')
    B = jload('keff/cp1_optima.json')
    W = jload('keff/lwr_optima.json')
    Bb = jload('keff/cp1_calscan.json')
    levels = ['Part 1\nslab', 'Model A\nlattice', r'Model B' '\n' r'max $k_\infty$', 'Model B\nrefined']
    series = {
        'CP-1, UO$_2$ lumps': dict(col=RED, mk='o', ref=P_CP1, vals=[
            val.get('slab_opt_D_class'), A.get('cp1_uo2', {}).get('Pgood', {}).get('quad_peak'),
            B.get('B_uo2', {}).get('x_opt'), Bb.get('uo2', {}).get('x_opt')],
            errs=[None, None, B.get('B_uo2', {}).get('x_opt_err'), Bb.get('uo2', {}).get('x_opt_err')]),
        'CP-1, metal lumps': dict(col=BLUE, mk='s', ref=P_CP1, vals=[
            None, A.get('cp1_metal', {}).get('Pgood', {}).get('quad_peak'),
            B.get('B_metal', {}).get('x_opt'), Bb.get('metal', {}).get('x_opt')],
            errs=[None, None, B.get('B_metal', {}).get('x_opt_err'), Bb.get('metal', {}).get('x_opt_err')]),
        'PWR, hot': dict(col=AMBER, mk='D', ref=P_PWR, vals=[
            None, A.get('lwr_hot', {}).get('Pgood', {}).get('quad_peak'),
            W.get('B_lwr_hot', {}).get('x_opt'), W.get('B_lwr_maxwell', {}).get('x_opt')],
            errs=[None, None, W.get('B_lwr_hot', {}).get('x_opt_err'), W.get('B_lwr_maxwell', {}).get('x_opt_err')]),
        'PWR, cold': dict(col=GREEN, mk='^', ref=P_PWR, vals=[
            None, A.get('lwr_cold', {}).get('Pgood', {}).get('quad_peak'),
            W.get('B_lwr_cold', {}).get('x_opt'), None],
            errs=[None, None, W.get('B_lwr_cold', {}).get('x_opt_err'), None]),
    }
    fig, ax = plt.subplots(figsize=(style.COL1, 2.45))
    off = {'CP-1, UO$_2$ lumps': -0.12, 'CP-1, metal lumps': -0.04, 'PWR, hot': 0.04, 'PWR, cold': 0.12}
    out = {}
    for lab, s in series.items():
        x, y, e = [], [], []
        for i, (v, er) in enumerate(zip(s['vals'], s['errs'])):
            if v is None or not np.isfinite(v):
                continue
            x.append(i + off[lab]); y.append(v / s['ref']); e.append((er or 0) / s['ref'])
        if not x:
            continue
        ax.errorbar(x, y, yerr=e, color=s['col'], marker=s['mk'], ms=4.0 if s['mk'] != 'D' else 3.4,
                    mfc='white' if 'metal' in lab or 'cold' in lab else s['col'], mew=1.0,
                    lw=0.9, ls='-', capsize=1.5, label=lab)
        out[lab] = dict(zip(['slab', 'modelA', 'modelB', 'modelB_refined'], s['vals']))
    ax.axhline(1.0, color=INK, lw=0.6)
    ax.text(len(levels) - 0.6, 1.015, 'as built', ha='right', va='bottom', fontsize=6.8, color=INK)
    ax.set_yscale('log')
    ax.set_yticks([0.8, 1, 1.5, 2, 3, 4, 5])
    ax.set_yticklabels(['0.8', '1', '1.5', '2', '3', '4', '5'])
    ax.minorticks_off()
    ax.set_ylim(0.75, 5.2)
    ax.set_xticks(range(len(levels)))
    ax.set_xticklabels(levels, fontsize=7.2)
    ax.set_xlim(-0.45, len(levels) - 0.55)
    ax.set_ylabel('predicted / actual spacing')
    ax.grid(axis='x', visible=False)
    ax.legend(loc='upper right', fontsize=6.5)
    style.save(fig, ROOT / 'figures' / 'summary')
    (RUN / 'summary_optima.json').write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
