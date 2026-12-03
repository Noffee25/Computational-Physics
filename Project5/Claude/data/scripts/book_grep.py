"""Search the extracted Reed book text page by page.
usage: python book_grep.py <book.txt> <regex> [context_chars]
Prints PDF page index (1-based, from form feeds) and the first/last lines of
the page (which usually contain the printed page number / running head)."""
import re
import sys

path, pat = sys.argv[1], sys.argv[2]
ctx = int(sys.argv[3]) if len(sys.argv) > 3 else 200
pages = open(path, encoding='utf-8', errors='replace').read().split('\f')
rx = re.compile(pat, re.I)
for i, pg in enumerate(pages, start=1):
    for m in rx.finditer(pg):
        lines = [l for l in pg.strip().splitlines() if l.strip()]
        head = lines[0][:60] if lines else ''
        tail = lines[-1][:60] if lines else ''
        s = max(0, m.start() - ctx)
        e = min(len(pg), m.end() + ctx)
        snippet = pg[s:e].replace('\n', ' ')
        print(f"--- PDF p{i} | head: {head!r} | tail: {tail!r}")
        print("   ", snippet)
