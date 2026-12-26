# SPDX-License-Identifier: MIT
"""Draw a DRT map on shared time bins with a single smoothing weight."""
import warnings

import numpy as np

from drt import drt


def plot_series(series, path, lam, inductance=False, vmax=None):
    import matplotlib.pyplot as plt


    cycles = sorted(series)
    if len(cycles) < 2 or not np.isfinite(cycles).all() or lam == "auto":
        raise ValueError("Provide at least two cycles and one fixed lambda")
    curves = []
    flagged = []
    for cycle in cycles:
        result = drt(series[cycle], lam, inductance)
        curve = result["distribution"]
        grid = np.array(curve["tau_s"])
        if curves and (grid.shape != tau.shape or not np.allclose(grid, tau, atol=0, rtol=1e-8)):
            raise ValueError("Spectra must share the same relaxation-time grid")
        tau = grid
        curves.append(curve["gamma_ohm_per_ln_tau"])
        if result["warnings"]:
            flagged.append(cycle)
    if flagged:
        warnings.warn(f"Check individual DRT diagnostics for {len(flagged)} cycles")
    peak = np.max(curves)
    if peak <= 0:
        raise ValueError("No nonzero DRT to plot")
    with plt.rc_context({"font.family": ["Times New Roman", "DejaVu Serif"],
                         "mathtext.fontset": "stix", "font.size": 12,
                         "axes.linewidth": 1.55, "xtick.direction": "in", "ytick.direction": "in",
                         "xtick.major.width": 1.55, "ytick.major.width": 1.55}):
        fig, ax = plt.subplots(figsize=(8, 4.25), layout="constrained")
        top = peak if vmax is None else vmax
        if not np.isfinite(top) or top <= 0:
            raise ValueError("Expected positive color limit")
        cmap = plt.get_cmap("viridis").with_extremes(over="#ed7248")
        field = ax.contourf(np.log10(tau), cycles, curves, levels=np.linspace(0, top, 41),
                            cmap=cmap, extend="max" if peak > top else "neither")
        ax.set(xlabel=r"$\log_{10}(\tau\,/\,\mathrm{s})$", ylabel="Cycle number")
        ax.tick_params(length=5)
        ticks = np.linspace(0, top, 6)
        bar = fig.colorbar(field, ax=ax, pad=.03, ticks=ticks, format="%.2g")
        bar.set_label(r"$\gamma(\ln\tau)$  ($\Omega$)")
        fig.savefig(path, dpi=240)
        plt.close(fig)
