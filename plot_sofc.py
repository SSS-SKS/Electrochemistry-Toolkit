# SPDX-License-Identifier: MIT
"""Compare measured spectra, joint DRT and apparent activation energies."""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from diagnostics import STYLE


def render(folder, path):
    palette = ["#1b507f", "#168781", "#87a449", "#df8e30", "#b43642"]
    with plt.rc_context({**STYLE, "font.size": 11}):
        fig, axes = plt.subplots(2, 3, figsize=(13, 7.2))
        fig.subplots_adjust(left=.067, right=.986, top=.86, bottom=.10, hspace=.43, wspace=.31)
        for i, gas in enumerate(["air", "hydrogen"]):
            d = json.loads((folder/f"{gas}.json").read_text(encoding="utf8"))
            ax, bx, cx = axes[i]
            for j, (temp, a, fit, drt) in enumerate(zip(d["temps"], d["measured"], d["ecm"], d["joint"])):
                f, re, im = np.array(a).T
                color = palette[j]
                ax.plot(fit["real"], -np.array(fit["imag"]), color=color, lw=1.5)
                points = np.unique(np.r_[np.arange(0, len(f), 3), len(f)-1])
                ax.plot(re[points], -im[points], "o", ms=3.6, mfc="white", mec=color, mew=.85)
                curve = drt["curve"]
                bx.semilogx(curve["tau_s"], curve["gamma_ohm_per_ln_tau"],
                            lw=1.65, color=color, label=f"{temp} °C")
            bx.axvspan(1/(2*np.pi*min(f)), max(curve["tau_s"]), color="#e9e5dd", zorder=-1)
            bx.set(xlim=(1e-3, max(curve["tau_s"])), ylim=(0, None),
                   xlabel=r"Relaxation time $\tau$ (s)", ylabel=r"$\gamma(\ln\tau)$ ($\Omega$)")
            ax.set(xlabel=r"$Z'$ ($\Omega$)", ylabel=r"$-Z''$ ($\Omega$)")
            for key, label, marker, color, style in [
                    ("joint", "Joint DRT", "o", "#15558a", "-"),
                    ("ecm", "Circuit", "s", "#bb492b", "--"),
                    ("source", "Reference", "+", "#20252b", ":")]:
                fit = d["fits"][key]
                cx.plot(fit["x"], fit["line"], style, color=color, lw=1.3,
                        label=f"{label}   {fit['Ea_eV']:.3f} eV")
                cx.plot(fit["x"], fit["y"], marker, mec=color, mfc="none",
                        ms={"joint": 9, "ecm": 6, "source": 6}[key])
            cx.legend(frameon=False, fontsize=9, loc="upper right", handlelength=1.6)
            cx.set(xlabel=r"$1000/T$ (K$^{-1}$)", ylabel=r"$\ln(T\,/\,\mathrm{ASR})$")
            for j, (panel, name) in enumerate(zip((ax, bx, cx), ("Nyquist", "Joint DRT", "Arrhenius"))):
                title = "Air" if not i else r"Wet H$_2$"
                panel.set_title(f"({chr(97+3*i+j)})  {title}   ·   {name}", loc="left", pad=8)
                panel.tick_params(top=True, right=True)
        fig.legend(*axes[0, 1].get_legend_handles_labels(), ncol=5, loc="upper center",
                   frameon=False, fontsize=12, handlelength=2.8)
        fig.savefig(path, dpi=240)
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    render(args.folder, args.out)
