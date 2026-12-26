# SPDX-License-Identifier: MIT
"""Render the public State V series results produced by validate_series.py."""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from diagnostics import BLUE, RED, STYLE


def plot(folder, out):
    def read(name):
        return json.loads((folder/name).read_text(encoding="utf8"))

    ci = read("intervals.json")["windows"]
    temps = read("temperatures.json")
    cycles = read("cycles.json")
    with plt.rc_context(STYLE):
        fig, axs = plt.subplots(1, 3, figsize=(12.6, 4), layout="constrained",
                                gridspec_kw={"width_ratios": [1, 1.25, .95]})
        ax = axs[0]
        y = np.arange(len(ci))+1
        ax.hlines(y, [p["low"] for p in ci], [p["high"] for p in ci], color=BLUE, lw=3)
        ax.scatter([p["R_ohm"] for p in ci], y, color=RED, edgecolors="white",
                   linewidths=.6, zorder=3, s=40)
        ax.set(yticks=y, ylabel="Window", xlabel=r"Resistance ($\Omega$)")
        ax.invert_yaxis()
        ax.margins(y=.13, x=.1)
        ax.set_title("(a)   Cycle 121, 95% intervals", loc="left", pad=10)
        for ax, data in zip(axs[1:], (cycles, temps)):
            ids = sorted({p["id"] for t in data["tracks"] for p in t})
            for key in ids:
                pts = [(x, p) for x, t in zip(data["conditions"], data["tracks"])
                       for p in t if p["id"] == key]
                color = [BLUE, "#278377", "#945393", RED][key % 4]
                ax.semilogy([x for x, p in pts], [p["tau_s"]*1000 for x, p in pts],
                            "o-", color=color, lw=1.3, ms=3.5 if data is cycles else 5)
                for x, p in pts:
                    if p["ambiguous"]:
                        ax.scatter(x, p["tau_s"]*1000, s=64, facecolor="none", edgecolor="k")
            ax.margins(y=.1)
            ax.set_ylabel(r"Relaxation time $\tau$ (ms)")
        axs[1].set_title("(b)   Cell 25C01", loc="left", pad=10)
        axs[1].set_xlabel("Cycle number")
        axs[2].set_title("(c)   Three cells, cycle 121", loc="left", pad=10)
        axs[2].set(xlabel="Temperature (°C)", xticks=temps["conditions"])
        fig.savefig(out, dpi=240)
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.folder, args.output)
