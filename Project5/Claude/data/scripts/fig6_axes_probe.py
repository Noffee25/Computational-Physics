"""Probe axis lines / ticks of Fermi (1952) Fig. 6 (journal p. 551) in a 400-dpi render.
usage: python fig6_axes_probe.py <png>"""
import sys
import numpy as np
from PIL import Image

im = np.asarray(Image.open(sys.argv[1]).convert('L')).astype(float)
X0, Y0, X1, Y1 = 1640, 520, 2900, 2420
sub = im[Y0:Y1, X0:X1] < 128          # dark pixels
cols = sub.sum(axis=0)
rows = sub.sum(axis=1)
print("strong vertical lines (x, count):")
for i in np.argsort(cols)[::-1][:12]:
    print("  ", X0 + i, cols[i])
print("strong horizontal lines (y, count):")
for i in np.argsort(rows)[::-1][:12]:
    print("  ", Y0 + i, rows[i])
