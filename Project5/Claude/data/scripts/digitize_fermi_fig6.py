"""Digitize the open-circle data points of Fermi, Am. J. Phys. 20, 536 (1952),
Appendix II, Fig. 6 ("Intensity of reaction during construction", journal p. 551)
from a 400-dpi render of PDF page 17.

usage: python digitize_fermi_fig6.py <page17_400dpi.png> <overlay_out.png> <csv_out>

Axis calibration (pixel coordinates in the 400-dpi render, found with
fig6_ticks_probe.py):
  y ticks: 4000 cpm @ y=969.5, 3000 @ 1287.5, 2000 @ 1605.5, 1000 @ 1921.5, 200 @ 2175.5
  x ticks: layer 20 @ x=2144.5, 40 @ 2460.5, 60 @ 2779.5
"""
import sys
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage

png, overlay_out, csv_out = sys.argv[1], sys.argv[2], sys.argv[3]
img = Image.open(png).convert('L')
im = np.asarray(img).astype(float)
dark = (im < 140).astype(float)

# --- axis calibration (least squares on tick positions) ---
yt = np.array([969.5, 1287.5, 1605.5, 1921.5, 2175.5])
yv = np.array([4000., 3000., 2000., 1000., 200.])
ay, by = np.polyfit(yt, yv, 1)            # cpm = ay*y + by
xt = np.array([2144.5, 2460.5, 2779.5])
xv = np.array([20., 40., 60.])
ax, bx = np.polyfit(xt, xv, 1)            # layer = ax*x + bx
print(f"calibration: cpm = {ay:.4f}*y + {by:.1f}   layer = {ax:.5f}*x + {bx:.3f}")
print(f"  y(0 cpm) = {-by/ay:.1f} px; x(layer 0) = {-bx/ax:.1f} px")

# --- ring template matching inside the plot frame ---
X0, X1, Y0, Y1 = 1830, 2720, 655, 2228
sub = dark[Y0:Y1, X0:X1]
best = None
for r in (6.0, 6.5, 7.0, 7.5, 8.0, 8.5):
    R = int(r + 4)
    yy, xx = np.mgrid[-R:R + 1, -R:R + 1]
    rr = np.hypot(xx, yy)
    ring = ((rr >= r - 1.5) & (rr <= r + 1.0)).astype(float)
    inner = (rr <= r - 3.0).astype(float)
    tmpl = ring / ring.sum() - inner / inner.sum()
    score = ndimage.correlate(sub, tmpl, mode='constant')
    if best is None:
        best = score
    else:
        best = np.maximum(best, score)
score = best
thr = 0.45
mx = ndimage.maximum_filter(score, size=15)
pk = np.argwhere((score == mx) & (score > thr))
pts = []
for (py, px) in pk:
    y, x = py + Y0, px + X0
    pts.append((x, y, score[py, px]))
pts.sort()
# keep only strong ring matches (true circle centres; weaker peaks are side lobes)
pts = [p for p in pts if p[2] > 0.85]
merged = []
for x, y, s in pts:
    if merged and abs(x - merged[-1][0]) <= 3 and abs(y - merged[-1][1]) <= 3:
        mx_, my_, ms_ = merged[-1]
        merged[-1] = ((mx_ + x) / 2, (my_ + y) / 2, max(ms_, s))
    else:
        merged.append((x, y, s))
pts = merged
rows = []
for x, y, s in pts:
    L = ax * x + bx
    c = ay * y + by
    rows.append((L, c, x, y, s))
    print(f"x={x:7.1f} y={y:7.1f} score={s:.2f}  layer={L:6.2f}  cpm={c:7.1f}")

# vertical line (criticality marker) position
vx = 2724.5
print(f"vertical line at x={vx} -> layer {ax*vx+bx:.2f}")

with open(csv_out, 'w') as f:
    f.write("# Digitized from Fermi, Am. J. Phys. 20, 536 (1952), Fig. 6, p. 551 (approximate; +-0.3 layer, +-15 cpm)\n")
    f.write("layer_completed,counts_per_minute,x_px,y_px,match_score\n")
    for L, c, x, y, s in rows:
        f.write(f"{L:.2f},{c:.0f},{x:.1f},{y:.1f},{s:.3f}\n")

# overlay for visual check
ov = img.convert('RGB')
d = ImageDraw.Draw(ov)
for L, c, x, y, s in rows:
    d.ellipse([x - 14, y - 14, x + 14, y + 14], outline=(255, 0, 0), width=3)
ov = ov.crop((1640, 520, 2900, 2420)).resize((630, 950))
ov.save(overlay_out)
