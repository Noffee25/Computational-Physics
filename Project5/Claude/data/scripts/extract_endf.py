#!/usr/bin/env python3
"""List the ENDF/B-VIII.0 neutron zip and extract only the requested members.

Usage:
  python -I extract_endf.py <zipfile> <outdir> list
  python -I extract_endf.py <zipfile> <outdir> extract <pattern> [<pattern> ...]

Members are matched by their basename (e.g. n-092_U_235.endf).  Extraction
writes only the basename into <outdir> (no paths from the archive are used),
so a malicious member name cannot escape <outdir>.
"""
import os
import sys
import zipfile


def main():
    zpath, outdir, mode = sys.argv[1], sys.argv[2], sys.argv[3]
    with zipfile.ZipFile(zpath) as zf:
        infos = zf.infolist()
        if mode == "list":
            for zi in infos:
                print(f"{zi.file_size:12d}  {zi.filename}")
            print(f"# {len(infos)} members")
            return
        wanted = set(sys.argv[4:])
        os.makedirs(outdir, exist_ok=True)
        found = set()
        for zi in infos:
            base = os.path.basename(zi.filename)
            if base in wanted:
                if not base or base.startswith('.') or '/' in base or '\\' in base:
                    continue
                dest = os.path.join(outdir, base)
                with zf.open(zi) as src, open(dest, "wb") as dst:
                    dst.write(src.read())
                found.add(base)
                print(f"extracted {zi.filename} -> {dest} ({zi.file_size} bytes, CRC {zi.CRC:08x})")
        missing = wanted - found
        if missing:
            print("MISSING:", sorted(missing))


if __name__ == "__main__":
    main()
