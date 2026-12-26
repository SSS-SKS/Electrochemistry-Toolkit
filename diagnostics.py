# SPDX-License-Identifier: MIT
"""Diagnostic plots and a paired JSON report for the native Origin exporter."""
import argparse
import json
from pathlib import Path

import numpy as np

from drt import drt
from electrochem import read_csv
from lin_kk import lin_kk
from peaks import sensitivity

STYLE = {"font.family": ["Times New Roman", "DejaVu Serif"], "font.size": 12,
         "mathtext.fontset": "stix", "axes.linewidth": 1.55, "xtick.direction": "in",
         "ytick.direction": "in", "xtick.major.width": 1.55, "ytick.major.width": 1.55}
BLUE, RED = "#15558a", "#bb492b"


def plot_kk(kk, path):
    import matplotlib.pyplot as plt

    data = kk["reconstruction"]
    f = np.asarray(data["f_Hz"])
    order = np.argsort(f)
    with plt.rc_context(STYLE):
        fig, axes = plt.subplots(2, 1, figsize=(7.4, 4.9), sharex=True, layout="constrained")
        for ax, key, label, color in zip(axes, ("real", "imag"), ("Re", "Im"), (BLUE, RED)):
            y = np.asarray(data[f"residual_{key}_pct"])
            ax.axhline(0, color="0.4", ls="--", lw=.85)
            ax.semilogx(f[order], y[order], "o-", ms=4.6, lw=1.25, color=color)
            ax.set_ylabel(r"$\Delta\mathrm{" + label + r"}\,Z\,/\,|Z|$  (%)")
            ax.tick_params(which="both", top=True, right=True)
            ax.margins(y=.17)
        axes[0].set_title(f"Lin-KK     |     {kk['elements']} RC terms     |     "
                          f"Complex RMS  {kk['rms_pct']:.3f}%", loc="left", pad=10)
        axes[-1].set_xlabel("Frequency (Hz)")
        fig.savefig(path, dpi=240)
        plt.close(fig)


def plot_drt(fit, path):
    import matplotlib.pyplot as plt

    tau = np.asarray(fit["distribution"]["tau_s"])
    g = np.asarray(fit["distribution"]["gamma_ohm_per_ln_tau"])
    scans = fit["sensitivity"]
    peaks = fit["areas"]["peaks"]
    with plt.rc_context(STYLE):
        fig, (ax, bar) = plt.subplots(1, 2, figsize=(10, 4.1), layout="constrained",
                                      gridspec_kw={"width_ratios": [1.65, 1]})
        inner = slice(4, -4)
        for i, (s, color) in enumerate(zip(scans, ("#b9512c", "#e0a55a", BLUE, "#47a493", "#685296"))):
            ax.semilogx(tau[inner], s["density"][inner], color=color, lw=2.2 if i == 2 else 1.1,
                        label=f"{s['lam']:.0e}", zorder=5 if i == 2 else 2)
        for i, p in enumerate(peaks):
            a, b = p["start"], p["stop"]
            ax.fill_between(tau[a:b], g[a:b], color=(BLUE, RED)[i % 2], alpha=.14)
        ax.legend(ncol=3, frameon=False, fontsize=9, handlelength=1.6)
        ax.set_ylim(0, max(max(s["density"][inner]) for s in scans)*1.35 or 1)
        ax.set(xlabel=r"Relaxation time $\tau$ (s)", ylabel=r"$\gamma(\ln\tau)$  ($\Omega$)")
        ax.set_title(r"(a)   Interior DRT by $\lambda$", loc="left", pad=9)
        x = np.arange(len(peaks))
        if len(peaks):
            y = np.asarray([s["fixed_R_ohm"] for s in scans])
            bar.bar(x, y[2], color=BLUE, width=.64)
            bar.errorbar(x, y[2], yerr=[y[2]-y.min(0), y.max(0)-y[2]], fmt="none",
                         ecolor=RED, lw=1.4, capsize=3)
        else:
            bar.text(.5, .5, "No interior peaks", ha="center", transform=bar.transAxes)
        bar.set_xticks(x, [str(i+1) for i in x], fontsize=10)
        bar.set(xlabel="Window in order of increasing time", ylabel=r"Resistance ($\Omega$)")
        bar.set_title("(b)   Fixed windows", loc="left", pad=9)
        fig.savefig(path, dpi=240)
        plt.close(fig)


def report(rows, lam="auto", inductance=False):
    fit = drt(rows, lam, inductance)
    fit["sensitivity"] = sensitivity(rows, fit, inductance)
    return dict(kk=lin_kk(rows), drt=fit)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("csv", type=Path)
    p.add_argument("--inductance", action="store_true")
    args = p.parse_args()
    print(json.dumps(report(read_csv(args.csv, "eis"), inductance=args.inductance),
                     allow_nan=False))
