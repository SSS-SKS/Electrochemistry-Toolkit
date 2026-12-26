# SPDX-License-Identifier: MIT
"""Peak-specific activation energies, circuit comparison and oxygen response."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import t

from sofc import KB, arrhenius, circuit, fit_ecm


def criteria(n, rss, k):
    """k counts circuit parameters plus the estimated residual variance."""
    if n <= k+1 or not np.isfinite(rss) or rss <= 0:
        raise ValueError("Information criteria need n > k+1 and positive finite RSS")
    dev = n*np.log(rss/n)
    return dict(AICc=float(dev+2*k+2*k*(k+1)/(n-k-1)), BIC=float(dev+k*np.log(n)))


def compare(rows):
    n = 2*len(rows)
    if len(rows) < 12:
        raise ValueError("Need at least 12 complex observations")
    a = np.asarray(rows, dtype=float)
    a = a[a[:, 0].argsort()]
    test = np.arange(2, len(a)-1, 5)
    train = np.delete(a, test, axis=0)
    f, re, im = a[test].T
    candidates = []
    for order in (1, 2, 3):
        result = fit_ecm(rows, order)
        k = 3+3*order
        rss = len(rows)*(result["rms_pct"]/100)**2
        result.update(order=order, k=k, rss=rss, **criteria(n, rss, k))
        validation = fit_ecm(train, order)
        pars = [(b["R"], b["tau_s"], b["n"]) for b in validation["branches"]]
        pred = circuit(f, validation["Rs"], validation["L_H"], pars)
        result["holdout_pct"] = float(100*np.sqrt(np.mean(abs(pred/(re+1j*im)-1)**2)))
        candidates.append(result)
    winners = {}
    for metric in ("AICc", "BIC"):
        values = np.array([c[metric] for c in candidates])
        delta = values-values.min()
        weights = np.exp(-.5*delta)
        winners[metric] = int(values.argmin()+1)
        for c, diff, w in zip(candidates, delta, weights/weights.sum()):
            c["delta_"+metric] = float(diff)
            c["weight_"+metric] = float(w)
    chosen = candidates[winners["BIC"]-1]
    near_floor = any(b["n"] < .31 for b in chosen["branches"])
    close = any(np.diff(np.log10([b["tau_s"] for b in chosen["branches"]])) < .35)
    return dict(near_floor=near_floor, close=close, best=winners, candidates=candidates, selected=chosen["order"],
                review=bool(near_floor or close or winners["AICc"] != winners["BIC"] or chosen["bound_hit"]
                            or chosen["rank"] < chosen["k"]-1
                            or sorted(c["delta_BIC"] for c in candidates)[1] < 2))


def peak_fits(data, key="independent_tracks", power=1):
    temps, groups = data["temps"], data[key]
    if len(temps) != len(groups):
        raise ValueError("Mismatched temperatures and peak groups")
    results = []
    for label in sorted({p["id"] for group in groups for p in group}):
        pts = [(temp, p) for temp, group in zip(temps, groups) for p in group if p["id"] == label]
        info = dict(id=label, temps=[v for v, _ in pts], tau_s=[p["tau_s"] for _, p in pts],
                    ASR=[p["R_ohm"]*data["area_cm2"]/data["electrodes"] for _, p in pts])
        if any(p["ambiguous"] for _, p in pts):
            info["excluded"] = "ambiguous match"
        elif len(pts) < 3:
            info["excluded"] = "fewer than three temperatures"
        else:
            info["area"] = arrhenius(info["temps"], info["ASR"], power)
            info["time"] = arrhenius(info["temps"], info["tau_s"], 0)
        results.append(info)
    return results


def analyze_report(data):
    power = data["fits"]["joint"]["power"]
    return dict(temps=data["temps"], independent=peak_fits(data, power=power),
                joint=peak_fits(data, "tracks", power),
                circuits=[compare(rows) for rows in data["measured"]])


def oxygen(rows, power=1, reference_c=650., reference_fraction=.21):
    """ln(T^p/ASR) = b0 + b1*x + b2*u + b3*x*u, centered 1000/T and ln(pO2)."""
    a = np.asarray(rows, dtype=float)
    if (a.ndim != 2 or a.shape[1] != 3 or not np.isfinite(a).all() or power not in (0, 1)
            or not np.isfinite(reference_c) or reference_c <= -273.15
            or not 0 < reference_fraction <= 1):
        raise ValueError("Expected Celsius, oxygen fraction, ASR and valid reference")
    c, p, r = a.T
    if (len(set(c)) < 3 or len(set(p)) < 3 or min(c) <= -273.15
            or min(p) <= 0 or max(p) > 1 or min(r) <= 0):
        raise ValueError("Need three temperatures and fractions, 0 < fraction <= 1, ASR > 0")
    if len(set(zip(c, p))) != len(a):
        raise ValueError("Aggregate replicates before fitting")
    temp = c+273.15
    x = 1000/temp-1000/(reference_c+273.15)
    u = np.log(p/reference_fraction)
    design = np.column_stack([np.ones(len(c)), x, u, x*u])
    y = np.log(temp**power/r)
    models = {}
    for size, key in [(3, "additive"), (4, "interaction")]:
        mat = design[:, :size]
        b, _, rank, _ = np.linalg.lstsq(mat, y, rcond=None)
        if rank != size or len(y) <= size:
            raise ValueError("Insufficient independent temperature and pressure contrasts")
        pred = mat@b
        residual = y-pred
        df = len(y)-size
        cov = (residual@residual/df)*np.linalg.inv(mat.T@mat)
        ci = t.ppf(.975, df)*np.sqrt(np.maximum(0, np.diag(cov)))
        errors = []
        for level in np.unique(c):
            test = c == level
            coef, _, rank, _ = np.linalg.lstsq(mat[~test], y[~test], rcond=None)
            if rank != size:
                raise ValueError("Leaving one temperature out produces a singular design")
            errors.extend(y[test]-mat[test]@coef)
        models[key] = dict(coefficients=b.tolist(), halfwidth95=ci.tolist(),
                           predicted_ASR=(temp**power/np.exp(pred)).tolist(),
                           cv_log_rmse=float(np.sqrt(np.mean(np.square(errors)))),
                           Ea_eV=float(-1000*KB*b[1]), order=float(b[2]))
    b = models["interaction"]["coefficients"]
    return dict(rows=a.tolist(), power=power, reference_c=reference_c,
                reference_fraction=reference_fraction, models=models,
                orders=[[float(v), float(b[2]+b[3]*x[c == v][0])] for v in np.unique(c)],
                energies=[[float(v), float(-1000*KB*(b[1]+b[3]*u[p == v][0]))] for v in np.unique(p)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("spectra", "oxygen"))
    parser.add_argument("input", type=Path)
    parser.add_argument("--power", type=int, choices=(0, 1))
    args = parser.parse_args()
    with args.input.open(encoding="utf-8-sig", newline="") as stream:
        if args.mode == "spectra":
            if args.power is not None:
                parser.error("spectra uses the convention from sofc.py")
            report = analyze_report(json.load(stream))
        else:
            reader = csv.reader(stream)
            if next(reader, []) != ["temp_C", "oxygen_fraction", "ASR_ohm_cm2"]:
                parser.error("Expected temp_C,oxygen_fraction,ASR_ohm_cm2")
            report = oxygen(list(reader), 1 if args.power is None else args.power)
    print(json.dumps(report, allow_nan=False))
