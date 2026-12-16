# extract_rbnz_fig3.py
# Recover the soil-dryness series and drought bars from Figure 3 of
# Chipeniuk, Jacob & Turnip (2026), "El Nino, droughts and the New Zealand business cycle",
# RBNZ Analytical Note. The chart is vector graphics, so values are exact as plotted.
#
# Usage (from sophie/):
#   pdftocairo -svg -f 8 -l 8 "El Nino droughts and the New Zealand business cycle.pdf" fig3.svg
#   python -I ajare_rebuild/R/extract_rbnz_fig3.py fig3.svg ajare_rebuild/data/raw_new
# Checks: gridlines z=-3..4 (linear fit resid < 1e-4), 32 year ticks 1995-2026 (resid < 0.3 days),
# points land on mid-quarter dates, recovered series has mean 0 / SD 1.
import re, sys, datetime as dt, statistics as st
svg, outdir = sys.argv[1], sys.argv[2]
s = open(svg, encoding="utf-8").read()
paths = re.findall(r'<path[^>]*/>', s)
def pts(d): return [(float(a), float(b)) for a, b in re.findall(r'[ML] ([-\d.]+) ([-\d.]+)', d)]
blue = [p for p in paths if 'stroke:rgb(0%,0%,100%)' in p]; assert len(blue) == 1
P = pts(re.search(r' d="([^"]+)"', blue[0]).group(1))

# --- y calibration: gridlines (local coords) are z = -3..4
grid_y = sorted({round(pts(re.search(r' d="([^"]+)"', p).group(1))[0][1], 6) for p in paths
                 if 'stroke:rgb(61.599731%' in p or ('stroke:rgb(0%,0%,0%)' in p and 'stroke-width:0.14' in p)})
grid_y = [y for y in grid_y]; assert len(grid_y) == 8, grid_y
z = list(range(-3, 5))
n = 8; mx = sum(grid_y)/n; mz = sum(z)/n
b = sum((g-mx)*(v-mz) for g, v in zip(grid_y, z)) / sum((g-mx)**2 for g in grid_y); a = mz - b*mx
resid = max(abs(a + b*g - v) for g, v in zip(grid_y, z)); print(f"y calib: z = {a:.6f} + {b:.6f}*y  (max grid resid {resid:.2e})")

# --- x calibration: 32 year ticks = 1 Jan 1995 .. 1 Jan 2026
ticks = sorted({round(pts(re.search(r' d="([^"]+)"', p).group(1))[0][0], 6) for p in paths
                if 'stroke:rgb(12.89978%' in p and 'fill:none' in p
                and (lambda q: abs(q[0][0]-q[1][0]) < 1e-3 and abs(q[0][1]-6.838464) < 1e-3)(pts(re.search(r' d="([^"]+)"', p).group(1)))})
assert len(ticks) == 32, len(ticks)
days = [(dt.date(1995+i, 1, 1) - dt.date(1995, 1, 1)).days for i in range(32)]
mt = sum(ticks)/32; md = sum(days)/32
bx = sum((t-mt)*(d-md) for t, d in zip(ticks, days)) / sum((t-mt)**2 for t in ticks); ax = md - bx*mt
tres = max(abs(ax + bx*t - d) for t, d in zip(ticks, days)); print(f"x calib: day = {ax:.3f} + {bx:.4f}*x (max tick resid {tres:.2f} days)")
x2date = lambda x: dt.date(1995, 1, 1) + dt.timedelta(days=ax + bx*x)

# --- map points to quarters (mid-quarter dates)
rows = []; offs = []
for x, y in P:
    d = x2date(x); q = (d.month-1)//3 + 1
    mid = dt.date(d.year, 3*q-1, 15); offs.append((d - mid).days)
    rows.append((f"{d.year}Q{q}", d.isoformat(), a + b*y))
qs = [r[0] for r in rows]; assert len(set(qs)) == len(qs), "duplicate quarters"
# check consecutive
def qi(s): return int(s[:4])*4 + int(s[5]) - 1
assert all(qi(qs[i+1]) - qi(qs[i]) == 1 for i in range(len(qs)-1)), "gap in quarters"
print(f"points {len(rows)}: {qs[0]} .. {qs[-1]}; plotted-date offset from 15th of mid-month: min {min(offs)} max {max(offs)} days")
vals = [r[2] for r in rows]
print(f"mean {st.mean(vals):.3f} sd {st.stdev(vals):.3f} min {min(vals):.3f} ({qs[vals.index(min(vals))]}) max {max(vals):.3f} ({qs[vals.index(max(vals))]})")
with open(f"{outdir}/soil_dryness_RBNZ_AN2026_fig3.csv", "w", newline="") as f:
    f.write("quarter,plotted_date,soil_dryness_z\n")
    for r in rows: f.write(f"{r[0]},{r[1]},{r[2]:.4f}\n")

# --- drought bars: filled pinkish rects in page coords; local = (page - e)/a
A, E = 1.982434, 70.819107
bars = []
for p in paths:
    if 'fill:rgb(92.199707%,87.5%,84.698486%)' in p and 'stroke:none' in p:
        xs = [pt[0] for pt in pts(re.search(r' d="([^"]+)"', p).group(1))]
        l, r = (min(xs)-E)/A, (max(xs)-E)/A
        bars.append((x2date(l), x2date(r)))
bars.sort()
with open(f"{outdir}/drought_episodes_RBNZ_AN2026_fig3.csv", "w", newline="") as f:
    f.write("bar_start,bar_end\n")
    for l, r in bars: f.write(f"{l.isoformat()},{r.isoformat()}\n"); print("  drought bar", l, "to", r)
