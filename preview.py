# SPDX-License-Identifier: MIT
"""Draw only the built-in mathematical examples, without reading user files."""
from pathlib import Path
from tempfile import TemporaryDirectory
import math
from electrochem import read_csv, tafel, eis
from synthetic import generate

with TemporaryDirectory() as tmp:
    d = Path(tmp)
    generate(d)
    t = read_csv(d/"tafel.csv", "tafel")
    e = read_csv(d/"eis.csv", "eis")
a = tafel(t, 1e-5, 1e-2)
b = eis(e)
svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 385" font-family="Times New Roman,serif" fill="#153c54" font-size="18">',
       '<rect width="1000" height="385" fill="#f5fafc" rx="18"/>']


def text(x, y, label, size=18, anchor="middle"):
    svg.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}">{label}</text>')


def panel(left, title, x_ticks, y_ticks, xlabel, ylabel, points, color):
    text(left, 45, title, 26, "start")
    text(left, 81, ylabel, 18, "start")
    for i, label in enumerate(x_ticks):
        x = left + 375*i/(len(x_ticks)-1)
        svg.append(f'<path d="M{x} 98v188" stroke="#d5e2e9"/>')
        text(x, 309, label)
    for i, label in enumerate(y_ticks):
        y = 286 - 188*i/(len(y_ticks)-1)
        svg.append(f'<path d="M{left} {y}h375" stroke="#d5e2e9"/>')
        text(left-12, y+6, label, anchor="end")
    text(left+187, 341, xlabel)
    xy = [(left+375*x,286-188*y) for x,y in points]
    coords = " ".join(f"{x:.2f},{y:.2f}" for x,y in xy)
    svg.append(f'<polyline points="{coords}" fill="none" stroke="{color}" stroke-width="3"/>')
    for x,y in xy[::2]:
        svg.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="3" fill="white" stroke="{color}" stroke-width="2"/>')


panel(74, f'Tafel   /   {a["slope_mV_dec"]:.0f} mV per decade', [-5,-4,-3,-2], [80,140,200,260,320],
      "log₁₀ (|j| / A cm⁻²)", "Overpotential (mV)",
      [((math.log10(j)+5)/3, (v*1000-80)/240) for j,v in t], "#087971")
panel(560, f'Nyquist   /   Rct = {b["Rct_ohm"]:.0f} Ω', [0,15,30,45], [0,5,10,15,20],
      "Re Z (Ω)", "−Im Z (Ω)", [(re/45,-im/20) for _,re,im in e], "#3065a0")
text(500, 374, "Synthetic curves   ·   No experimental data", 16)
Path("preview.svg").write_text("\n".join(svg+["</svg>"]), encoding="utf-8", newline="\n")
