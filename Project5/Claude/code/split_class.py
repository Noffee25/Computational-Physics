"""Split the PHYS250 class file fermisubroutines.f into one file per subroutine,
byte-for-byte (comment banners stay with the routine that follows them), so that
individual routines (e.g. RANDM) can be swapped at link time without editing code.
Usage: python -I split_class.py <fermisubroutines.f> <outdir>"""
import sys, pathlib, re
src = pathlib.Path(sys.argv[1]).read_text()
out = pathlib.Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
lines = src.splitlines(keepends=True)
starts = [i for i, l in enumerate(lines) if re.match(r'^\s+SUBROUTINE\s+(\w+)', l)]
# each piece begins right after the previous routine's END line
pieces, prev_end = [], 0
for k, s in enumerate(starts):
    name = re.match(r'^\s+SUBROUTINE\s+(\w+)', lines[s]).group(1)
    e = s
    while not re.match(r'^\s+END\s*$', lines[e]):
        e += 1
    pieces.append((name, prev_end, e + 1))
    prev_end = e + 1
tail = ''.join(lines[prev_end:])
txt = {}
for idx, (name, a, b) in enumerate(pieces):
    body = ''.join(lines[a:b]) + (tail if idx == len(pieces) - 1 else '')
    txt[name] = body
    (out / f'fermi_{name}.f').write_text(body)
assert ''.join(txt[n] for n, _, _ in pieces) == src, 'split is not lossless'
print('split OK:', ', '.join(n for n, _, _ in pieces))
