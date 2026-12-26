# SPDX-License-Identifier: MIT
"""Integrate nonoverlapping DRT bins and compare identical windows across fits."""
import math


def windows(density, guard=4):
    import numpy as np
    from scipy.signal import find_peaks

    # Exclude both edges before evaluating relative prominence.
    core = np.asarray(density)[guard:-guard]
    if len(core) < 3 or max(core) <= 0:
        return []
    ids, props = find_peaks(core, prominence=.05*max(core))
    bounds = [[int(l+guard), int(i+guard), int(r+guard+1)] for l, i, r in
              zip(props["left_bases"], ids, props["right_bases"])]
    for left, right in zip(bounds, bounds[1:]):
        if left[2] > right[0]:
            a, b = left[1], right[1]
            split = a + int(np.argmin(density[a:b+1])) + 1
            left[2] = right[0] = split
    return bounds


def integrate(curve, bounds=None):
    tau = curve["tau_s"]
    g = curve["gamma_ohm_per_ln_tau"]
    step = math.log(tau[-1]/tau[0])/(len(tau)-1)
    if bounds is None:
        bounds = windows(g)
    peaks = []
    for start, apex, stop in bounds:
        peaks.append(dict(start=start, stop=stop, tau_s=tau[apex],
                          lower_s=tau[start]*math.exp(-step/2),
                          upper_s=tau[stop-1]*math.exp(step/2),
                          R_ohm=math.fsum(g[start:stop])*step))
    edge = math.fsum([*g[:4], *g[-4:]])*step
    other = math.fsum(g[4:-4])*step - math.fsum(p["R_ohm"] for p in peaks)
    return dict(peaks=peaks, edge_R_ohm=edge, unassigned_interior_R_ohm=max(0., other))


def sensitivity(rows, fit, inductance=False):
    from drt import drt

    ref = fit["lambda_value"]
    bounds = windows(fit["distribution"]["gamma_ohm_per_ln_tau"])
    scans = []
    for factor in (.01, .1, 1, 10, 100):
        trial = fit if factor == 1 else drt(rows, ref*factor, inductance)
        curve = trial["distribution"]
        fixed = integrate(curve, bounds)
        scans.append(dict(lam=trial["lambda_value"], rmse_ohm=trial["complex_rmse_ohm"],
                          integrated_R_ohm=trial["integrated_R_ohm"],
                          edge_R_ohm=fixed["edge_R_ohm"],
                          detected_tau_s=[p["tau_s"] for p in trial["areas"]["peaks"]],
                          fixed_R_ohm=[p["R_ohm"] for p in fixed["peaks"]],
                          density=curve["gamma_ohm_per_ln_tau"], warnings=trial["warnings"]))
    return scans
