# SPDX-License-Identifier: MIT
"""Summarize grouped transfer and plot the public PrOx comparison."""
import argparse
import json
import math
from pathlib import Path
from statistics import mean

MODELS = ["Old", "Phys", "Joint"]
LABELS = ["Baseline", "Physics", "Joint"]
METRICS = {"relative": "Complex error (%)", "shape": "Arc shape error (%)",
           "imaginary": "Imaginary error (%)"}


def summary(data, key):
    scores = data["scores"]
    out = {"Temperature": sorted({s["temp"] for s in scores})}
    for name in MODELS:
        out[name] = [mean(s[key] for s in scores if s["model"] == name and s["temp"] == t)
                     for t in out["Temperature"]]
    return out


def spectrum(data, temp, p=.05):
    rows = sorted((r for r in data["points"] if r["temp"] == temp and r["fraction"] == p),
                  key=lambda r: r["Hz"])
    if not rows:
        raise ValueError("PrOx plot needs 5% oxygen at 400, 450 and 500 °C")
    cols = {"LogHz": [math.log10(r["Hz"]) for r in rows]}
    for key in ["Re", "JointRe", "minRe", "maxRe", "OldRe", "PhysRe"]:
        cols[key] = [r[key] for r in rows]
    return cols


def origin(data, out):
    from origin_diffusion import project

    with project(data, out) as (book, table, graph):
        for key in ["scores", "targets", "points"]:
            table(key.title(), data[key])
        for kind in ["RQ", "G", "Ws"]:
            table("Fit"+kind, [r for r in data["parameters"] if kind in r["model"]])
        for key, label in METRICS.items():
            w = book("Mean"+key, summary(data, key))
            graph(key.title(), [(w, 0, i+1, name) for i, name in enumerate(LABELS)],
                  "Held-out temperature (°C)", label, (390, 510, 50))
        for t, limits in [(400, (35, 70, 5)), (450, (18, 23.5, 1)), (500, (8.8, 11, .4))]:
            w = book("OxyFive"+str(t), spectrum(data, t))
            graph("Out"+str(t), [(w, 0, i+1, name) for i, name in
                  enumerate(["Measured", "Joint", "Min", "Max"])],
                  f"log\\-(10) (f / Hz)    {t} °C, 5% oxygen", r"Z' (\g(W) cm\+(2))",
                  (-1.6, 4.9, 1), ylim=limits, symbols=True)


def plot(data, out):
    import matplotlib.pyplot as plt
    from diagnostics import STYLE, BLUE, RED

    teal = "#008478"
    with plt.rc_context(STYLE):
        fig, axes = plt.subplots(2, 3, figsize=(12, 6.6), layout="constrained")
        for ax, (key, label) in zip(axes[0], METRICS.items()):
            cols = summary(data, key)
            for name, title, color, marker, ls in zip(MODELS, LABELS, [BLUE, RED, teal],
                                                       ["o", "s", "^"], ["-", "--", ":"]):
                ax.plot(cols["Temperature"], cols[name], ls, marker=marker, color=color,
                        lw=1.9, ms=7 if name == "Phys" else 5, mfc="white" if name == "Phys" else color,
                        label=title)
            ax.set(xticks=cols["Temperature"], xlim=(390, 510), ylabel=label,
                   xlabel="Held-out temperature (°C)")
            ax.set_ylim(0, ax.get_ylim()[1]*1.25)
            ax.legend(loc="upper center", frameon=False, ncol=3, fontsize=10,
                      handlelength=1.5, columnspacing=.9)
        for ax, t in zip(axes[1], [400, 450, 500]):
            cols = spectrum(data, t)
            x = cols["LogHz"]
            ax.plot(x, cols["Re"], "o", mfc="white", mec=BLUE, ms=4, label="Data", zorder=4)
            ax.plot(x, cols["JointRe"], lw=2, color=teal, label="Joint")
            ax.fill_between(x, cols["minRe"], cols["maxRe"], color=teal, alpha=.2, label="Range")
            ax.set(xlabel=r"$\log_{10}(f\,/\,\mathrm{Hz})$", ylabel=r"$Z^\prime$ (Ω cm$^2$)")
            lo, hi = ax.get_ylim()
            ax.set_ylim(lo, hi+.23*(hi-lo))
            ax.legend(loc="upper center", frameon=False, ncol=3, fontsize=10,
                      handlelength=1.5, columnspacing=.9)
            ax.set_title(f"{t} °C held out, 5% oxygen", fontsize=12)
        for ax, letter in zip(axes.flat, "abcdef"):
            ax.text(-.14, 1.04, letter, transform=ax.transAxes, weight="bold", fontsize=15)
        fig.savefig(out, dpi=240)
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = json.loads(args.report.read_text(encoding="utf-8-sig"))
    (origin if args.output.suffix.lower() == ".opju" else plot)(data, args.output.resolve())
