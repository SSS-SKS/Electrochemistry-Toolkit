# SPDX-License-Identifier: MIT
"""Deterministic validation. No lab files are read."""
import json
import math
import random
from statistics import fmean
from drt import drt
from electrochem import tafel
from screening import screen


def spectrum(seed, taus=(.001, .1), noise=.02):
    rng = random.Random(seed)
    rows = []
    for k in range(97):
        f = 10**(-2+k/16)
        z = 4+sum(r/(1+2j*math.pi*f*t) for r,t in zip((12,24), taus))
        rows.append((f, z.real+rng.gauss(0, noise), z.imag+rng.gauss(0, noise)))
    return rows


def polarization(seed, noise=.0006):
    rng = random.Random(seed)
    points = []
    for k in range(81):
        x = -6+k/20
        curve = .10*(max(-5-x,0)**2 + max(x+3,0)**2)
        eta = .4+.060*x+curve+rng.gauss(0,noise)
        points.append((10**x, eta))
    return points


def validate(repeats=20, lam=.0001, start=0):
    peaks, slopes, rmses, resistance, spans, leakage = [], [], [], [], [], []
    for seed in range(start, start+repeats):
        rows = spectrum(seed)
        fit = drt(rows, lam)
        if len(fit["peak_tau_s"]) == 2:
            peaks.append(max(abs(math.log10(v/t)) for v,t in
                             zip(fit["peak_tau_s"], (.001,.1))))
        rmses.append(fit["complex_rmse_ohm"])
        resistance.append(abs(fit["integrated_R_ohm"]-36)/36)
        curve = polarization(seed)
        lo, hi = screen(curve)["window_A_cm2"]
        result = tafel(curve, lo, hi)
        slopes.append(result["slope_mV_dec"])
        spans.append(result["decades"])
        leakage.append(max(0, -5-math.log10(lo), math.log10(hi)+3))
    return dict(first_seed=start, trials=repeats, regularization=lam, two_peaks=len(peaks),
                worst_peak_error_dec=max(peaks, default=None),
                mean_complex_rmse_ohm=fmean(rmses), max_R_error_fraction=max(resistance),
                mean_slope_mV_dec=fmean(slopes), max_slope_error_mV_dec=max(abs(s-60) for s in slopes),
                min_window_dec=min(spans), max_extension_dec=max(leakage))


if __name__ == "__main__":
    reports = [validate(lam=k) for k in (.0001,.001,.01)]
    reports.append(validate(repeats=50, start=100))
    print(json.dumps(reports, indent=2))
