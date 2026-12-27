# SPDX-License-Identifier: MIT
"""Public arc benchmark plots and editable Origin worksheets."""
import argparse
import json
import math
from pathlib import Path
from statistics import mean

CASES = [("PrOx", 450, .05, "PrOx, 5% oxygen", "PrOx"),
         ("NC air", 690, 1, "NC, air", "Nano"),
         ("LSCrMn wetH2", 690, 1, "LSCrMn, wet hydrogen", "Chromite")]


def select(data, tag, temp, group):
    rows = sorted([p for p in data["points"] if (p["series"], p["temp"], p["group"])
                   == (tag, temp, group)], key=lambda p: p["Hz"], reverse=True)
    cols = {key: [p[key] for p in rows] for key in
            ["real", "negIm", "fitRe", "fitNegIm", "singleRe", "singleNegIm"]}
    cols["LogHz"] = [math.log10(p["Hz"]) for p in rows]
    cols["Low"] = [p["fitNegIm"]-p["halfIm"] for p in rows]
    cols["High"] = [p["fitNegIm"]+p["halfIm"] for p in rows]
    return cols


def plot(data, out):
    import matplotlib.pyplot as plt
    from diagnostics import STYLE, BLUE, RED

    teal = "#007F76"
    with plt.rc_context(STYLE):
        fig, axes = plt.subplots(2, 3, figsize=(12, 6.4), layout="constrained")
        for i, (tag, t, p, title, name) in enumerate(CASES):
            c = select(data, tag, t, p)
            a, b = axes[:, i]
            unit = r"Ω cm$^2$" if i == 0 else "Ω"
            a.plot(c["real"], c["negIm"], "o", mfc="white", mec=BLUE, ms=4, label="Measured")
            a.plot(c["singleRe"], c["singleNegIm"], "--", lw=1.5, color=RED, label="One RQ")
            a.plot(c["fitRe"], c["fitNegIm"], color=teal, lw=2, label="Two RQ")
            a.set(xlabel=r"$\Delta Z^\prime$ ("+unit+")", ylabel=r"$-Z^{\prime\prime}$ ("+unit+")")
            a.set_title(f"{title}  ·  {t} °C", fontsize=12)
            a.set_aspect("equal", adjustable="box")
            x = c["LogHz"]
            b.plot(x, c["negIm"], "o", mfc="white", mec=BLUE, ms=3.5, label="Measured")
            b.plot(x, c["fitNegIm"], color=teal, lw=1.8, label="MAP")
            b.fill_between(x, c["Low"], c["High"], color=teal, alpha=.17, label="95% PI")
            b.set(xlabel=r"$\log_{10}(f\,/\,\mathrm{Hz})$", ylabel=r"$-Z^{\prime\prime}$ ("+unit+")")
            for ax in (a, b):
                lo, hi = ax.get_ylim()
                if ax is a:
                    left, right = ax.get_xlim()
                    width = max(right-left, (hi-lo)*1.28/.75)
                    ax.set_xlim((left+right-width)/2, (left+right+width)/2)
                    ax.set_ylim(lo, lo+.75*width)
                else:
                    ax.set_ylim(lo, hi+.26*(hi-lo))
                ax.legend(loc="upper center", frameon=False, ncol=3, fontsize=9.5,
                          handlelength=1.5, columnspacing=.85, handletextpad=.4)
        for ax, letter in zip(axes.flat, "abcdef"):
            ax.text(-.15, 1.04, letter, transform=ax.transAxes, weight="bold", fontsize=15)
        fig.savefig(out, dpi=240)
        plt.close(fig)


def origin(data, out):
    from origin_diffusion import project
    with project(data, out) as (book, table, graph):
        table("Parameters", data["parameters"])
        table("AllPoints", data["points"])
        table("Noise", data["sensitivity"])
        prox = [s for s in data["scores"] if s["series"] == "PrOx"]
        table("PrScores", prox)
        table("OtherScores", [s for s in data["scores"] if s["series"] != "PrOx"])
        keys = ["Old", "pooled", "double"]
        temps = [400, 450, 500]
        w = book("ArcErrors", {"Temp": temps, **{
            k: [mean(s[k] for s in prox if s["temp"] == t) for t in temps] for k in keys}})
        graph("ArcCV", [(w, 0, j+1, lab) for j, lab in enumerate(["Baseline", "Pooled", "Grouped"])],
              "Held-out temperature (°C)", "Arc error (%)", (390, 510, 50))
        for tag, t, p, title, name in CASES:
            c = select(data, tag, t, p)
            w = book(name+"Data", c)
            unit = r"\g(W) cm\+(2)" if p != 1 else r"\g(W)"
            ymax = max(c["High"])
            graph(name+"Arc", [(w, 0, 1, "Measured"), (w, 2, 3, "Two RQ"), (w, 4, 5, "One RQ")],
                  rf"\g(D)Z' ({unit})    {title}, {t} °C", f"-Z'' ({unit})",
                  ylim=(-.05*ymax, 1.2*ymax), symbols=True)
            graph(name+"Band", [(w, 6, j, lab) for j, lab in
                  [(1, "Measured"), (3, "MAP"), (7, "Lower"), (8, "Upper")]],
                  rf"log\-(10) (f / Hz)    {title}, {t} °C", f"-Z'' ({unit})",
                  ylim=(min(c["Low"])-.06*ymax, 1.1*ymax), symbols=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = json.loads(args.report.read_text(encoding="utf-8-sig"))
    (origin if args.output.suffix.lower() == ".opju" else plot)(data, args.output.resolve())
