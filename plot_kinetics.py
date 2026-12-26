# SPDX-License-Identifier: MIT
"""Paired public LSCrMn-SDC example. Optional local STF70 figure."""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from diagnostics import STYLE

COLORS = ["#17578D", "#188876", "#C15C31", "#804988"]


def plot(folder, output, oxygen=False):
    def read(name):
        return json.loads((folder/(name+".json")).read_text(encoding="utf-8-sig"))

    with plt.rc_context(STYLE):
        if oxygen:
            fig, axes = plt.subplots(1, 3, figsize=(12.6, 4.3), layout="constrained")
            d = read("oxygen")
            for ax, (key, label) in zip(axes, [("RCPE1", "(a)   RQ 1"), ("RCPE2", "(b)   RQ 2"),
                                               ("sum", "(c)   Paired sum")]):
                fit = d[key]["models"]["interaction"]
                c, p, r = np.asarray(d[key]["rows"]).T
                for j, temp in enumerate(np.unique(c)):
                    ix = c == temp
                    ax.loglog(p[ix]*100, r[ix], "o", mfc="white", mec=COLORS[j], ms=5)
                    ax.loglog(p[ix]*100, np.array(fit["predicted_ASR"])[ix],
                              color=COLORS[j], label=f"{temp:g} °C")
                ax.set_title(label, loc="left")
                ax.set_xlabel("Oxygen fraction (%)")
            axes[0].set_ylabel(r"ASR ($\Omega$ cm$^2$)")
            handles, labels = axes[0].get_legend_handles_labels()
            fig.get_layout_engine().set(rect=(0, .09, 1, .91))
            fig.legend(handles, labels, ncol=4, loc="lower center", frameon=False, fontsize=10,
                       bbox_to_anchor=(.5, .026))
            fig.text(.5, .008, "Adapted from A. Mroziński  |  10.34808/025x-zd88 and 10.34808/287t-yk82  |  CC BY-NC 4.0",
                     fontsize=8, ha="center")
        else:
            fig, axes = plt.subplots(1, 3, figsize=(13, 4.4), layout="constrained")
            i = 0
            for gas, title, ax in zip(("air", "hydrogen"), ("(b)   Air", r"(c)   Wet H$_2$"), axes[1:]):
                d = read(gas)
                for peak in d["independent"]:
                    if "area" not in peak:
                        continue
                    a = peak["area"]
                    name = ("Air" if gas == "air" else r"Wet H$_2$")+f" P{peak['id']}"
                    axes[0].plot(a["x"], a["line"], color=COLORS[i])
                    axes[0].plot(a["x"], a["y"], "o", mfc="white", mec=COLORS[i], mew=1.4,
                                 label=f"{name}   {a['Ea_eV']:.3f} eV")
                    i += 1
                for j in range(3):
                    y = [r["candidates"][j]["holdout_pct"] for r in d["circuits"]]
                    ax.plot(d["temps"], y, "o-", ms=5, color=COLORS[j], label=f"{j+1} RQ")
                ax.set(xlabel="Temperature (°C)", ylabel="Held-out relative RMS (%)", xticks=d["temps"])
                ax.set_title(title, loc="left")
                ax.set_ylim(0, ax.get_ylim()[1]*1.18)
                ax.legend(ncol=3, fontsize=9, loc="upper center", frameon=False, handlelength=1.3)
            axes[0].set_title("(a)   DRT peak areas", loc="left")
            axes[0].set(xlabel=r"$1000/T$ (K$^{-1}$)", ylabel=r"$\ln(T\,/\,\mathrm{ASR}_{peak})$")
            axes[0].set_ylim(axes[0].get_ylim()[0], axes[0].get_ylim()[1]+2.9)
            axes[0].legend(frameon=False, loc="upper right", fontsize=9)
        for ax in axes:
            ax.tick_params(which="both", top=True, right=True)
        fig.savefig(output, dpi=240)
        plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--oxygen", action="store_true")
    a = p.parse_args()
    plot(a.folder, a.output, a.oxygen)
