# SPDX-License-Identifier: MIT
"""PrOx comparison at fixed boundaries. Uses the public benchmark report."""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from diagnostics import STYLE

COLORS = ["#174b80", "#078178", "#c04a24", "#817590"]
LABELS = ["RQ + RQ", "Gerischer + RQ", "Ws + RQ", "Wo + RQ"]


def plot(report, path):
    models = report["models"]
    with plt.rc_context({**STYLE, "font.size": 11}):
        fig, axes = plt.subplots(2, 3, figsize=(13, 7.5))
        fig.subplots_adjust(left=.065, right=.985, top=.86, bottom=.10, wspace=.31, hspace=.45)
        a, b, c, d, e, f = axes.flat
        for ax in (a, b, c):
            ax.axhline(3.84146, color=".45", ls="--", lw=1)
            ax.set(ylabel=r"$-2\,\Delta\ln L$", ylim=(0, 8))
        for ax in (a, c):
            ax.axvline(0, color=".74", ls=":", lw=1)
        for model, color, label in zip(models, COLORS, LABELS):
            for r in model["profiles"]:
                if r["name"] == "fast_n":
                    continue
                ax = a if r["name"] == "fast_m" else b
                x, y = np.array(r["points"]).T
                ax.plot(x, y, color=color, lw=1.9)
                if ax is a and model["kind"] == "RQ":
                    c.plot(x, y, color=color, lw=1.9, label="50 kHz")
            for ax, key in [(d, "temperature"), (e, "oxygen")]:
                folds = model["folds"][key]
                levels = [v["level"]*(100 if ax is e else 1) for v in folds]
                values = [v["relative_pct"] for v in folds]
                ax.plot(levels, values, "o-", color=color, lw=1.7, ms=5.2,
                        label=label, mfc="white", mew=1.4)
        x, y = np.array(models[0]["cut_profile"]["points"]).T
        c.plot(x, y, color=COLORS[0], lw=1.8, ls="--", label="10 kHz")
        c.legend(frameon=False, loc="upper left", fontsize=9)
        for ax, limits in [(a, (-.18, .26)), (b, (.50, .615)), (c, (-.23, .34))]:
            ax.set_xlim(limits)
            ax.set_xlabel("Oxygen exponent, $m$")
        d.set(xticks=[400, 450, 500], xlabel="Held-out temperature (°C)")
        e.set_xscale("log")
        e.set_xticks([1, 3, 5, 10, 21], labels=["1", "3", "5", "10", "21"])
        e.set_xlabel("Held-out oxygen fraction (%)")
        for ax in (d, e):
            ax.set_ylabel("Mean relative error (%)")
            ax.set_ylim(0, ax.get_ylim()[1]*1.04)
        model = models[1]
        i = next(i for i, r in enumerate(model["fits"]) if r["temp"] == 450 and r["fraction"] == .05)
        _, re, im = np.array(report["measured"][i]).T
        f.plot(re, -im, "o", mfc="white", mec=".20", ms=4.2, label="Measured")
        for key, ls, text in [("temperature", "-", "450 °C out"), ("oxygen", "--", "5% out")]:
            test = next(r for fold in model["folds"][key] for r in fold["scores"]
                        if r["temp"] == 450 and r["fraction"] == .05)
            f.plot(test["real"], -np.array(test["imag"]), ls, color=COLORS[1], lw=1.65, label=text)
        f.set(xlabel=r"$Z'$ ($\Omega$ cm$^2$)", ylabel=r"$-Z''$ ($\Omega$ cm$^2$)")
        f.set_ylim(top=f.get_ylim()[1]*1.55)
        f.legend(fontsize=9, frameon=False, ncol=2, loc="upper center")
        for ax, title in zip(axes.flat, ["(a)  Fast branch", "(b)  Slow branch",
                                         "(c)  Fast RQ cutoff sensitivity", "(d)  Temperature transfer",
                                         "(e)  Oxygen transfer", "(f)  Gerischer + RQ at 450 °C, 5%"]):
            ax.set_title(title, loc="left", pad=9)
            ax.tick_params(top=True, right=True)
        fig.legend(*d.get_legend_handles_labels(), ncol=4, frameon=False, loc="upper center", fontsize=12)
        fig.savefig(path, dpi=240)
        plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("report", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    plot(json.loads(args.report.read_text(encoding="utf-8-sig")), args.out)
