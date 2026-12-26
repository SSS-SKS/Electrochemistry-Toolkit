# SPDX-License-Identifier: MIT
"""One temperature series per atmosphere. Input in Hz, ohm, signed imaginary ohm."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares, nnls
from scipy.linalg import block_diag
from scipy.stats import linregress, t

from lin_kk import lin_kk
from peaks import integrate
from series import load, track

KB = 8.617333262145e-5


def arrhenius(celsius, resistance, power=1):
    """ln(T**power / ASR) versus 1000/T, conditional Student-t slope interval."""
    kelvin = np.asarray(celsius, float)+273.15
    r = np.asarray(resistance, float)
    if (kelvin.ndim != 1 or kelvin.shape != r.shape or len(r) < 3 or power not in (0, 1)
            or len(set(kelvin)) != len(r) or not np.all(np.isfinite([kelvin, r]))
            or min(kelvin) <= 0 or min(r) <= 0):
        raise ValueError("Need at least three distinct temperatures and positive finite resistances")
    x = 1000/kelvin
    y = np.log(kelvin**power/r)
    fit = linregress(x, y)
    energy = -1000*KB*fit.slope
    delta = 1000*KB*t.ppf(.975, len(x)-2)*fit.stderr
    return dict(Ea_eV=float(energy), kJ_mol=float(96.48533212*energy),
                interval_eV=[float(energy-delta), float(energy+delta)],
                R2=float(fit.rvalue**2) if np.ptp(y) else None, power=power,
                x=x.tolist(), y=y.tolist(), line=(fit.slope*x+fit.intercept).tolist())


def circuit(f, rs, inductance, branches):
    jw = 2j*np.pi*np.asarray(f)
    return rs+jw*inductance+sum(r/(1+(jw*tau)**n) for r, tau, n in branches)


def fit_ecm(rows, order=2):
    """Modulus-weighted multi-start Rs + L + one to three series RQ arcs."""
    if order not in (1, 2, 3):
        raise ValueError("Choose 1, 2 or 3 branches")
    f, re, im = np.asarray(rows, dtype=float).T
    if not np.isfinite([f, re, im]).all() or min(f) <= 0 or len(set(f)) != len(f):
        raise ValueError("Use finite readings and distinct positive frequencies")
    z = re+1j*im
    if np.any(abs(z) == 0):
        raise ValueError("Zero impedance")
    rs = max(min(re), 1e-5)
    rp = max(max(re)-rs, .001)
    tau = 1/(2*np.pi*f[np.argmin(im)])
    low = 1/(20*np.pi*max(f))
    high = 10/(2*np.pi*min(f))
    lb = np.log([1e-10, 1e-14]+[1e-10, low, .3]*order)
    ub = np.log([1e10, 1.]+[1e10, high, 1.]*order)

    def model(x):
        a = np.exp(x)
        return circuit(f, a[0], a[1], a[2:].reshape(order, 3))

    def residual(x):
        err = (model(x)-z)/abs(z)
        return np.r_[err.real, err.imag]

    fits = []
    for frac, ratio in [(.01, .0001), (.05, .003), (.25, .05), (.5, .25)]:
        if order == 1:
            seed = [rp, tau*(.5+2*frac), .7+frac*.5]
        elif order == 2:
            seed = [rp*frac, tau*ratio, .8, rp*(1-frac), tau, .92]
        else:
            seed = [rp*frac/2, tau*ratio*.05, .8, rp*frac/2, tau*ratio, .85,
                    rp*(1-frac), tau, .92]
        start = np.log([rs, 5e-7]+seed)
        opt = least_squares(residual, np.clip(start, lb, ub), bounds=(lb, ub), max_nfev=1500)
        if opt.success:
            fits.append(opt)
    if not fits:
        raise ValueError("All circuit starts failed")
    best = min(fits, key=lambda r: r.cost)
    a = np.exp(best.x)
    branches = sorted(a[2:].reshape(order, 3), key=lambda b: b[1])
    pred = model(best.x)
    return dict(Rs=float(a[0]), L_H=float(a[1]), Rp=float(sum(a[2::3])),
                rank=int(np.linalg.matrix_rank(best.jac)),
                branches=[dict(R=float(r), tau_s=float(tau), n=float(n), Q=float(tau**n/r))
                          for r, tau, n in branches],
                bound_hit=bool(np.any(best.active_mask)), starts=len(fits),
                rms_pct=float(100*np.sqrt(np.mean(abs((pred-z)/z)**2))),
                real=pred.real.tolist(), imag=pred.imag.tolist())


def joint(temps, spectra, lam=1e-4, beta=.001, extension=1.0):
    """Fit normalized nonnegative RC masses with temperature and curvature penalties."""
    if not (np.isfinite([lam, beta, extension]).all() and lam > 0 and beta >= 0 and 0 <= extension <= 3):
        raise ValueError("Invalid regularization or time extension")
    inv = 1000/(np.asarray(temps)+273.15)
    if len(inv) != len(spectra) or len(inv) < 2 or not np.all(np.diff(inv) < 0):
        raise ValueError("Supply spectra in increasing temperature order")
    fmin = min(min(a[:, 0]) for a in spectra)
    fmax = max(max(a[:, 0]) for a in spectra)
    span = np.log10(fmax/fmin)+2*extension
    if not 1 <= span <= 20:
        raise ValueError("Unsupported frequency span")
    count = round(span*12)
    step = span*np.log(10)/count
    tau = 10**(-extension)*np.exp((np.arange(count)+.5)*step)/(2*np.pi*fmax)
    curv = np.diff(np.eye(count), n=2, axis=0)
    smooth = np.pad(curv, ((0, 0), (2, 0)))
    blocks, targets, kernels, scales = [], [], [], []
    for a in spectra:
        f, re, im = a.T
        z = re+1j*im
        scale = max(np.ptp(re), np.max(abs(im)))
        if not scale > 0 or min(abs(z)) == 0:
            raise ValueError("No usable impedance variation")
        k = np.column_stack((np.ones(len(f)), 1j*f/fmax, 1/(1+2j*np.pi*np.outer(f, tau))))
        # Relative complex squared error, averaged separately per spectrum.
        w = scale/abs(z)/np.sqrt(len(f))
        b = k*w[:, None]
        blocks.append(np.vstack([b.real, b.imag, np.sqrt(lam)*smooth]))
        targets.extend([re*w/scale, im*w/scale, np.zeros(len(curv))])
        kernels.append(k)
        scales.append(scale)
    design = block_diag(*blocks)
    if beta:
        delta = abs(np.diff(inv))
        grad = np.diff(np.eye(len(inv)), axis=0)*np.sqrt(beta*np.median(delta)/delta[:, None])
        penalty = np.kron(grad, np.pad(np.eye(count), ((0, 0), (2, 0))))
        design = np.vstack([design, penalty])
        targets.append(np.zeros(len(penalty)))
    coeff = nnls(design, np.concatenate(targets), maxiter=20*design.shape[1])[0]
    out = []
    for a, scale, k, row in zip(spectra, scales, kernels, coeff.reshape(len(inv), -1)):
        mass = row[2:]*scale
        pred = k @ (scale*row)
        z = a[:, 1]+1j*a[:, 2]
        outside = (tau < 1/(2*np.pi*max(a[:, 0]))) | (tau > 1/(2*np.pi*min(a[:, 0])))
        curve = dict(tau_s=tau.tolist(), gamma_ohm_per_ln_tau=(mass/step).tolist())
        out.append(dict(Rp=float(sum(mass)), Rs=float(scale*row[0]), L_H=float(scale*row[1]/(2*np.pi*fmax)),
                        outside_R=float(sum(mass[outside])), curve=curve,
                        rms_pct=float(100*np.sqrt(np.mean(abs((pred-z)/z)**2))),
                        real=pred.real.tolist(), imag=pred.imag.tolist(),
                        peaks=integrate(curve)["peaks"]))
    return out


def analyze(series, area, electrodes, lam=1e-4, beta=.001, extension=1., power=1):
    temps = sorted(series)
    if (len(temps) < 3 or not np.isfinite(temps).all() or min(temps) <= -273.15
            or electrodes not in (1, 2) or not np.isfinite(area) or area <= 0):
        raise ValueError("Check temperatures, active area and electrode count")
    spectra = [np.asarray(series[v], float) for v in temps]
    kk = [lin_kk(a) for a in spectra]
    independent = joint(temps, spectra, lam, 0, extension)
    coupled = joint(temps, spectra, lam, beta, extension)
    ecm = [fit_ecm(a) for a in spectra]
    fits = {}
    for key, results in [("joint", coupled), ("independent", independent), ("ecm", ecm)]:
        values = [r["Rp"]*area/electrodes for r in results]
        fits[key] = dict(ASR=values, **arrhenius(temps, values, power))
    return dict(temps=temps, area_cm2=area, electrodes=electrodes, lam=lam, beta=beta,
                extension=extension, fits=fits, joint=coupled, ecm=ecm,
                independent_tracks=track([r["peaks"] for r in independent], gate=.35),
                tracks=track([r["peaks"] for r in coupled], gate=.35),
                kk_rms_pct=[k["rms_pct"] for k in kk], measured=[a.tolist() for a in spectra])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", nargs="+", type=Path)
    p.add_argument("--temps", nargs="+", type=float, required=True)
    p.add_argument("--area", type=float, required=True)
    p.add_argument("--electrodes", type=int, choices=(1, 2), required=True)
    p.add_argument("--beta", type=float, default=.001)
    p.add_argument("--lam", type=float, default=.0001)
    p.add_argument("--extension", type=float, default=1.)
    p.add_argument("--power", type=int, choices=(0, 1), default=1)
    args = p.parse_args()
    if len(args.temps) != len(args.files) or len(set(args.temps)) != len(args.files):
        p.error("One distinct Celsius temperature per file")
    result = analyze(dict(zip(args.temps, map(load, args.files))), args.area, args.electrodes,
                     args.lam, args.beta, args.extension, args.power)
    print(json.dumps(result, allow_nan=False))
