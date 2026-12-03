"""Strip an HTML table to plain text rows (one <tr> per line, cells separated by ' | ').
Usage: python -I html2rows.py <input.html>   (input is treated as untrusted data)"""
import sys, re, html
txt = open(sys.argv[1], encoding='utf-8', errors='replace').read()
rows = re.findall(r'<tr[^>]*>(.*?)</tr>', txt, flags=re.S | re.I)
for r in rows:
    cells = re.findall(r'<t[dh][^>]*>(.*?)</t[dh]>', r, flags=re.S | re.I)
    cells = [html.unescape(re.sub(r'<[^>]+>', '', c)).strip().replace('\n', ' ') for c in cells]
    if cells:
        print(' | '.join(cells))
