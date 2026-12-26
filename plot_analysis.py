# SPDX-License-Identifier: MIT
"""Generate the README figure from synthetic seed 100 only."""
from pathlib import Path
from math import log10
from benchmark import polarization, spectrum
from screening import screen
from electrochem import tafel
from drt import drt

samples = polarization(100)
low, high = screen(samples)["window_A_cm2"]
reg = tafel(samples, low, high)
spec = drt(spectrum(100))
curve = spec["distribution"]
svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1060 405" font-family="Times New Roman,serif" font-size="17" fill="#183954">',
       '<rect width="1060" height="405" fill="#f4f8fc" rx="20"/>']


def label(x, y, text, size=17, anchor="middle"):
    svg.append(f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{anchor}">{text}</text>')


def path(coords, color="#b2c3d3", width=1, dashed=False):
    xy = " ".join(f"{x:.2f},{y:.2f}" for x,y in coords)
    dash = 'stroke-dasharray="5 4"' if dashed else ""
    svg.append(f'<polyline points="{xy}" fill="none" stroke="{color}" stroke-width="{width}" {dash}/>')


def axes(left, title, unit, xs, ys, axis):
    label(left, 43, title, 25, "start")
    label(left, 76, unit, 17, "start")
    for i, x in enumerate(xs):
        px = left+410*i/(len(xs)-1)
        path([(px,95),(px,295)])
        label(px,318,x)
    for i, y in enumerate(ys):
        py = 295-200*i/(len(ys)-1)
        path([(left,py),(left+410,py)])
        label(left-10,py+6,y,16,"end")
    label(left+205,346,axis,18)


def x1(j):
    return 69+(log10(j)+6)*102.5


def y1(v):
    return 295-v*500


svg.append(f'<rect x="{x1(low)}" y="95" width="{x1(high)-x1(low)}" height="200" fill="#d1efe9"/>')
axes(69, 'Tafel   /   %.2f mV per decade' % reg["slope_mV_dec"], "Overpotential (mV)",
     range(-6,-1), range(0,401,100), "log₁₀ (|j| / A cm⁻²)")
for j,v in samples:
    color = "#007a70" if low<=j<=high else "#8697a8"
    svg.append(f'<circle cx="{x1(j):.2f}" cy="{y1(v):.2f}" r="2.7" fill="{color}"/>')
path([(x1(j),y1(reg["intercept_V"]+reg["slope_mV_dec"]*log10(j)/1000))
      for j in (low,high)], "#173958", 2)
top = 10*(int(max(curve["gamma_ohm_per_ln_tau"])/10)+1)
axes(591, "DRT   /   two relaxation times", "γ (Ω per unit ln τ)",
     range(-5,2), [f"{top*i/4:g}" for i in range(5)], "log₁₀ (τ / s)")
for x in (-3,-1):
    px = 591+(x+5)*410/6
    path([(px,95),(px,295)],"#b45225",2,True)
path([(591+(log10(t)+5)*410/6,295-g*200/top)
      for t,g in zip(curve["tau_s"],curve["gamma_ohm_per_ln_tau"])],"#2466a0",3)
label(530,386,"Synthetic data   /   shaded: selected window   ·   dashed: input time constants",18)
Path("analysis.svg").write_text("\n".join(svg+["</svg>"]),encoding="utf-8",newline="\n")
