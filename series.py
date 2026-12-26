# SPDX-License-Identifier: MIT
"""DRT series, adjacent-condition matching and fixed-window wild bootstrap."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

from drt import drt
from electrochem import read_csv
from instruments import parse
from peaks import integrate, windows


def bootstrap(rows, lam, inductance=False, draws=1000, seed=42):
    """One sign per frequency preserves paired residuals. No failed fits discarded."""
    if draws < 100:
        raise ValueError("Use at least 100 draws")
    a = np.asarray(sorted(rows, key=lambda r: r[0]), dtype=float)
    fit = drt(a, lam, inductance)
    bounds = windows(fit["distribution"]["gamma_ohm_per_ln_tau"])
    if not bounds:
        raise ValueError("No resolvable interior windows")
    rec = fit["reconstruction"]
    pred = np.column_stack([rec["Zreal_ohm"], rec["Zimag_ohm"]])
    residual = a[:, 1:] - pred
    rng = np.random.default_rng(seed)
    sample = a.copy()
    estimates = []
    for _ in range(draws):
        sample[:, 1:] = pred + residual*rng.choice([-1, 1], (len(a), 1))
        trial = drt(sample, fit["lambda_value"], inductance)
        fixed = integrate(trial["distribution"], bounds)
        estimates.append([p["R_ohm"] for p in fixed["peaks"]])
    limits = np.percentile(estimates, [2.5, 50, 97.5], axis=0)
    intervals = [dict(**p, low=float(lo), median=float(mid), high=float(hi))
                 for p, (lo, mid, hi) in zip(fit["areas"]["peaks"], limits.T)]
    return dict(draws=draws, seed=seed, lam=fit["lambda_value"], windows=intervals,
                warnings=fit["warnings"])


def track(groups, gate=.25):
    """Assign peaks one-to-one by log10 time, never bridge a missing detection."""
    if not np.isfinite(gate) or gate <= 0:
        raise ValueError("Require positive distance in decades")
    result, previous, counter = [], [], 0
    for peaks in groups:
        old = np.log10([p["tau_s"] for p in previous])
        new = np.log10([p["tau_s"] for p in peaks])
        dist = np.abs(old[:, None]-new)
        allowed = dist <= gate
        # Dummy columns let any previous peak terminate independently.
        cost = np.where(allowed, dist, np.inf)
        dummy = np.full((len(old), len(old)), gate*(len(old)+1))
        i, j = linear_sum_assignment(np.hstack([cost, dummy]))
        match = {b: a for a, b in zip(i, j) if b < len(new)}
        current = []
        for k, p in enumerate(peaks):
            if k in match:
                src = match[k]
                label = previous[src]["id"]
                ambiguous = allowed[:, k].sum() > 1 or allowed[src].sum() > 1
            else:
                counter += 1
                label = counter
                ambiguous = allowed[:, k].any()
            current.append(dict(id=label, tau_s=p["tau_s"], R_ohm=p["R_ohm"],
                                ambiguous=bool(ambiguous)))
        result.append(current)
        previous = current
    return result


def analyze(series, lam=1e-5, inductance=False, gate=.25):
    x = sorted(series)
    if len(x) < 2 or not np.isfinite(x).all() or lam == "auto":
        raise ValueError("Provide two or more conditions and a common positive lambda")
    fits = [drt(series[v], lam, inductance) for v in x]
    tau = fits[0]["distribution"]["tau_s"]
    if any(not np.array_equal(tau, f["distribution"]["tau_s"]) for f in fits):
        raise ValueError("Require identical DRT grids")
    groups = [f["areas"]["peaks"] for f in fits]
    return dict(conditions=x, tau_s=tau, lam=lam, gate_dec=gate,
                tracks=track(groups, gate), warnings=[f["warnings"] for f in fits],
                gamma=[f["distribution"]["gamma_ohm_per_ln_tau"] for f in fits])


def load(path):
    return read_csv(path, "eis") if path.suffix.lower() == ".csv" else parse(path)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", nargs="+", type=Path)
    p.add_argument("--conditions", nargs="+", type=float)
    p.add_argument("--lam", type=float, default=1e-5)
    p.add_argument("--gate", type=float, default=.25)
    p.add_argument("--inductance", action="store_true")
    p.add_argument("--draws", type=int, default=1000)
    p.add_argument("--seed", type=int, default=42)
    args = p.parse_args()
    try:
        if len(args.files) == 1:
            output = bootstrap(load(args.files[0]), args.lam, args.inductance, args.draws, args.seed)
        else:
            x = args.conditions or list(range(1, len(args.files)+1))
            if len(x) != len(args.files) or len(set(x)) != len(x):
                p.error("One distinct condition per spectrum required")
            output = analyze(dict(zip(x, map(load, args.files))), args.lam, args.inductance, args.gate)
        print(json.dumps(output, allow_nan=False))
    except (ValueError, OSError) as exc:
        p.error(str(exc))
