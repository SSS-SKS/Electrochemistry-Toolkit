# SPDX-License-Identifier: MIT
"""Plot the PrOx benchmark, using area-normalized impedance as supplied."""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from diagnostics import STYLE


def plot(data, out):
    colors = ["#22538c", "#16887c", "#c34e28", "#85509a", "#a58819"]
    with plt.rc_context({**STYLE, "font.size": 11}):
        fig, axes = plt.subplots(2, 2, figsize=(10, 7.7), layout="constrained")
        a, b, c, d = axes.flat
        for j, group in enumerate(data["orders"]):
            r = next(t for t in group["tracks"] if t["id"] == group["dominant"])
            p = 100*np.asarray(r["p"])
            a.loglog(p, r["fitted"], color=colors[j])
            a.loglog(p, r["R"], "o", ms=6, color=colors[j], mfc="white", mew=1.6,
                     label=f"{group['temp']} °C    m = {r['m']:.3f}")
        a.set_xticks([1, 3, 5, 10, 21], labels=["1", "3", "5", "10", "21"])
        a.set(xlabel="Oxygen fraction (%)", ylabel=r"Peak resistance ($\Omega$ cm$^2$)", ylim=(.15, 110))
        a.legend(frameon=False, fontsize=9, loc="upper right")
        for r, measured in zip(data["conditions"], data["measured"]):
            if r["temp"] != 450:
                continue
            j = [1, 3, 5, 10, 21].index(round(r["p"]*100))
            _, re, im = np.array(measured).T
            b.plot(r["real"], -np.array(r["imag"]), color=colors[j], lw=1.5,
                   label=f"{r['p']*100:g}%")
            b.plot(re, -im, "o", mec=colors[j], ms=3, mfc="white")
        b.set(xlabel=r"$Z'$ ($\Omega$ cm$^2$)", ylabel=r"$-Z''$ ($\Omega$ cm$^2$)", ylim=(-.2, 3.35))
        b.legend(frameon=False, ncol=5, loc="upper center", handlelength=1.4, fontsize=9)
        for j, loc in enumerate([2, 9, 5, 12]):
            r = data["params"][loc]
            color = colors[j % 2]
            c.hlines(j, r["low"], r["high"], color=color, lw=2)
            c.plot(r["estimate"], j, "o", color=color, ms=7, label="50 kHz" if j == 0 else None)
            c.plot(data["fit_10kHz"][loc], j, "x", color="black", ms=7, mew=1.5,
                   label="10 kHz" if j == 0 else None)
        c.axvline(0, color=".5", lw=.8, ls="--")
        c.set_yticks(range(4), labels=[r"Fast  $m$", r"Slow  $m$", r"Fast  $q$", r"Slow  $q$"])
        c.set(ylim=(3.5, -.95), xlabel="Oxygen exponent")
        c.legend(frameon=False, loc="upper right", ncol=2, fontsize=9)
        h = d.imshow(data["correlations"], vmin=-1, vmax=1, cmap="RdBu_r", aspect="auto")
        keys = [r"$r$", r"$E_R$", "$m$", "$t$", r"$E_\tau$", "$q$", "$n$"]*2
        d.set_xticks(range(14), labels=keys, fontsize=9)
        d.set_yticks(range(14), labels=keys, fontsize=8)
        d.axvline(6.5, c="white", lw=1.5)
        d.axhline(6.5, c="white", lw=1.5)
        d.set_xlabel("Fast branch                      Slow branch")
        fig.colorbar(h, ax=d, shrink=.9, pad=.025, ticks=[-1, -.5, 0, .5, 1])
        for ax, title in zip(axes.flat, ["(a)   Dominant DRT peak", "(b)   Global fit at 450 °C",
                                         "(c)   Bootstrap 95% intervals and cutoff test",
                                         "(d)   Bootstrap parameter correlations"]):
            ax.set_title(title, loc="left", pad=9)
        fig.savefig(out, dpi=240)
        plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("report", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    plot(json.loads(args.report.read_text(encoding="utf-8-sig")), args.output)
