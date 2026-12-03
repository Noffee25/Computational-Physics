"""Find tick marks of Fermi (1952) Fig. 6 axes. usage: python fig6_ticks_probe.py <png>"""
import sys
import numpy as np
from PIL import Image

im = np.asarray(Image.open(sys.argv[1]).convert('L')).astype(float)
dark = im < 128
# y-axis ticks: short horizontal strokes just right of the left axis (x~1824)
band = dark[600:2260, 1829:1850].sum(axis=1)
ys = np.where(band >= 15)[0] + 600
print("y-tick rows:", ys)
# also ticks left of axis
bandL = dark[600:2260, 1800:1819].sum(axis=1)
print("y-tick rows (left side):", np.where(bandL >= 12)[0] + 600)
# x-axis ticks: short vertical strokes just above / below bottom axis (y~2233)
bandU = dark[2205:2228, 1830:2900].sum(axis=0)
print("x-tick cols above axis:", np.where(bandU >= 15)[0] + 1830)
bandD = dark[2238:2262, 1830:2900].sum(axis=0)
print("x-tick cols below axis:", np.where(bandD >= 15)[0] + 1830)
