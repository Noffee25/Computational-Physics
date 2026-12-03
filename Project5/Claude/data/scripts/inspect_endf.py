#!/usr/bin/env python3
"""Print a summary of an ENDF-6 file: header, sections, MF2 resonance ranges,
MF3 reaction list with thresholds/Q/interpolation laws, MF1/452 and MF5/MF6 MT91.

Usage: python -I inspect_endf.py <file.endf> [more files]
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from endf import read_endf, header_info, Section, read_mf3  # noqa: E402


def summarize(path):
    secs = read_endf(path)
    h = header_info(secs)
    print(f"===== {os.path.basename(path)}  MAT={h['MAT']} ZA={h['ZA']} AWR={h['AWR']} "
          f"LRP={h['LRP']} LFI={h['LFI']} NLIB={h['NLIB']} NVER={h['NVER']} EMAX={h['EMAX']:.4g} TEMP={h['TEMP']}")
    for t in h['text'][:6]:
        print("   |", t)
    mfs = sorted(set(k[0] for k in secs))
    print("MF present:", mfs)
    # MF2
    if (2, 151) in secs:
        s = Section(secs[(2, 151)])
        za, awr, _, _, nis, _ = s.cont()
        for _ in range(nis):
            zai, abn, _, lfw, ner, _ = s.cont()
            print(f" MF2: ZAI={zai} ABN={abn} LFW={lfw} NER={ner}")
            for _ in range(ner):
                el, eh, lru, lrf, nro, naps = s.cont()
                print(f"   range EL={el:.6g} EH={eh:.6g} LRU={lru} LRF={lrf} NRO={nro} NAPS={naps}")
                if nro != 0:
                    hd, tab = s.tab1()
                    print("     AP(E) table:", tab.x[:5], tab.y[:5])
                if lru == 0:
                    spi, ap, _, _, _, _ = s.cont()
                    print(f"     SPI={spi} AP={ap}")
                elif lru == 1 and lrf in (1, 2, 3):
                    spi, ap, lad, _, nls, nlsc = s.cont()
                    print(f"     SPI={spi} AP={ap} LAD={lad} NLS={nls} NLSC={nlsc}")
                    for _ in range(nls):
                        (awri, apl, l, lrx, n6, nrs), b = s.list()
                        er = b[0::6]
                        aj = b[1::6]
                        js = sorted(set(aj))
                        print(f"     l={l} AWRI={awri} APL/QX={apl} LRX={lrx} NRS={nrs} "
                              f"E=[{er.min():.4g},{er.max():.4g}] J values={js}")
                        if lrf == 3:
                            gn, gg, gfa, gfb = b[2::6], b[3::6], b[4::6], b[5::6]
                            print(f"        GN<0: {(gn < 0).sum()}  GG range [{gg.min():.4g},{gg.max():.4g}] "
                                  f"GFA!=0: {(gfa != 0).sum()} GFB!=0: {(gfb != 0).sum()} neg GFA {(gfa < 0).sum()} neg GFB {(gfb < 0).sum()}")
                            print(f"        first: {b[:6]}")
                        else:
                            gt, gn, gg, gf = b[2::6], b[3::6], b[4::6], b[5::6]
                            comp = gt - gn - gg - gf
                            print(f"        GT-GN-GG-GF max |.|={abs(comp).max():.3g}  GF!=0: {(gf != 0).sum()}  first {b[:6]}")
                elif lru == 1 and lrf == 7:
                    print("     LRF=7 (R-matrix limited) -- not summarised")
                    break
                elif lru == 2:
                    # unresolved
                    if lfw == 0 and lrf == 1:
                        spi, ap, lssf, _, nls, _ = s.cont()
                        print(f"     URR LFW=0 LRF=1 SPI={spi} AP={ap} LSSF={lssf} NLS={nls}")
                        for _ in range(nls):
                            (awri, _, l, _, n6, njs), b = s.list()
                    elif lfw == 1 and lrf == 1:
                        spi, ap, lssf, _, ne, nls = s.cont()
                        print(f"     URR LFW=1 LRF=1 SPI={spi} AP={ap} LSSF={lssf} NE={ne} NLS={nls}")
                        hd, es = s.list()
                        for _ in range(nls):
                            awri, _, l, _, njs, _ = s.cont()
                            for _ in range(njs):
                                s.list()
                    elif lrf == 2:
                        spi, ap, lssf, _, nls, _ = s.cont()
                        print(f"     URR LRF=2 SPI={spi} AP={ap} LSSF={lssf} NLS={nls}")
                        for _ in range(nls):
                            awri, _, l, _, njs, _ = s.cont()
                            for _ in range(njs):
                                (aj, _, intp, _, n6, ne), b = s.list()
                                print(f"        l={l} J={aj} INT={intp} NE={ne} "
                                      f"E range [{b[6]:.4g},{b[6 * ne]:.4g}] D(1st)={b[7]:.4g}")
    # MF1 452/455/456
    for mt in (452, 455, 456):
        if (1, mt) in secs:
            s = Section(secs[(1, mt)])
            za, awr, ldg, lnu, _, _ = s.cont()
            print(f" MF1/MT{mt}: LNU={lnu}")
    # MF3
    mts = sorted(k[1] for k in secs if k[0] == 3)
    print(" MF3 MTs:", mts)
    for mt in mts:
        d = read_mf3(secs, mt)
        t = d['tab']
        print(f"   MT{mt:4d} QM={d['QM']:.6g} QI={d['QI']:.6g} LR={d['LR']} NP={len(t.x)} "
              f"E=[{t.x[0]:.6g},{t.x[-1]:.6g}] INT={list(zip(t.nbt, t.itp))[:6]} y0={t.y[0]:.5g}")
    for mf in (4, 5, 6):
        mts = sorted(k[1] for k in secs if k[0] == mf)
        print(f" MF{mf} MTs:", mts)


if __name__ == '__main__':
    for p in sys.argv[1:]:
        summarize(p)
