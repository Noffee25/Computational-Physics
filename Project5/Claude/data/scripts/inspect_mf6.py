#!/usr/bin/env python3
"""Show the structure of MF6 (and MF5) for a given MT.
Usage: python -I inspect_mf6.py <file.endf> <MT>"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from endf import read_endf, Section  # noqa: E402


def main():
    path, mt = sys.argv[1], int(sys.argv[2])
    secs = read_endf(path, wanted_mf={5, 6})
    if (6, mt) in secs:
        s = Section(secs[(6, mt)])
        za, awr, jp, lct, nk, _ = s.cont()
        print(f"MF6/MT{mt}: ZA={za} AWR={awr} JP={jp} LCT={lct} NK={nk}")
        for k in range(nk):
            (zap, awp, lip, law, nr, np_), ytab = s.tab1()
            print(f"  product {k}: ZAP={zap} AWP={awp} LIP={lip} LAW={law} yield E=[{ytab.x[0]:.4g}..{ytab.x[-1]:.4g}] y={ytab.y[:3]}")
            if law == 1:
                (c1, c2, lang, lep, nr2, ne), interp = s.tab2()
                print(f"    LAW1: LANG={lang} LEP={lep} NE={ne} interp={interp}")
                for ie in range(ne):
                    (_, e, nd, na, nw, nep), b = s.list()
                    if ie < 3 or ie == ne - 1:
                        print(f"      E={e:.5g} ND={nd} NA={na} NEP={nep} E'[0..]={b[0::na + 2][:4]} f0={b[1::na + 2][:4]}")
            elif law in (2, 3, 4, 0):
                if law == 2:
                    (c1, c2, _, _, nr2, ne), interp = s.tab2()
                    for ie in range(ne):
                        s.list()
                print(f"    LAW{law} skipped")
            elif law == 7:
                (c1, c2, _, _, nr2, ne), interp = s.tab2()
                print(f"    LAW7 NE={ne}")
                for ie in range(ne):
                    (c1, e, _, _, nrm, nmu), interp2 = s.tab2()
                    for im in range(nmu):
                        (c1, mu, _, _, nr3, nep), t = s.tab1()
                    if ie < 2:
                        print(f"      E={e} NMU={nmu}")
            else:
                print("    unhandled law", law)
                break
    if (5, mt) in secs:
        s = Section(secs[(5, mt)])
        za, awr, _, _, nk, _ = s.cont()
        print(f"MF5/MT{mt}: NK={nk}")
        for k in range(nk):
            (u, _, _, lf, nr, np_), ptab = s.tab1()
            print(f"  subsection {k}: U={u} LF={lf} p(E)={ptab.y[:3]}")
            if lf in (7, 9):
                (_, _, _, _, nr, np_), th = s.tab1()
                print(f"    theta(E): E={th.x}  theta={th.y}")
            elif lf == 1:
                (c1, c2, _, _, nr, ne), interp = s.tab2()
                for ie in range(ne):
                    (c1, e, _, _, nr3, nf), g = s.tab1()
                    if ie < 3:
                        print(f"     E={e} NF={nf} E'=[{g.x[0]}..{g.x[-1]}]")
            else:
                print("    LF", lf)
                break


if __name__ == '__main__':
    main()
