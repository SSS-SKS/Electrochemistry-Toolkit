# SPDX-License-Identifier: MIT
"""Passive RC distribution on a uniform natural-log time grid."""
import math


def drt(rows, lam=0.0001, inductance=False):
    """Fit absolute complex residuals. Return JSON-ready diagnostics and curves."""
    try:
        import numpy as np
        from scipy.optimize import nnls
        from peaks import integrate
    except ImportError as exc:
        raise ValueError("DRT requires python -m pip install -r requirements-drt.txt") from exc
    if lam != "auto" and (not math.isfinite(lam) or lam <= 0):
        raise ValueError("lambda must be positive and finite")
    a = np.asarray(rows, dtype=float)
    if a.ndim != 2 or a.shape[1] != 3 or len(a) < 12 or not np.isfinite(a).all():
        raise ValueError("Need at least 12 finite frequency, real, imaginary triples")
    f, re, im = a.T
    if np.any(f <= 0) or len(np.unique(f)) != len(f):
        raise ValueError("Use distinct positive frequencies")
    if np.all(im >= 0):
        raise ValueError("Expected signed Im Z. No capacitive response detected")
    span = math.log10(max(f)) - math.log10(min(f))
    if not 2 <= span <= 15:
        raise ValueError("Supported frequency span: 2 to 15 decades")
    # Midpoint quadrature. Unknowns are resistance per bin, not density.
    count = round(span * 20)
    step = span * math.log(10) / count
    log_tau = -math.log(2*math.pi) - math.log(max(f)) + (np.arange(count)+.5)*step
    if np.max(np.abs(log_tau)) > 680:
        raise ValueError("Frequency scale outside supported range")
    tau = np.exp(log_tau)
    kernel = 1/(1+1j*np.exp(np.log(f[:, None]) + math.log(2*math.pi) + log_tau))
    base = [np.ones(len(f))]
    if inductance:
        base.append(1j*f/max(f))
    matrix = np.column_stack([*base, kernel])
    penalty = np.diff(np.eye(count), n=2, axis=0)
    penalty = np.pad(penalty, ((0, 0), (len(base), 0)))
    z = re + 1j*im

    def solve(idx, weight):
        block = matrix[idx]
        design = np.vstack((block.real, block.imag, math.sqrt(weight*len(idx))*penalty))
        rhs = np.concatenate((re[idx], im[idx], np.zeros(count-2)))
        try:
            return nnls(design, rhs, maxiter=20*count)[0]
        except RuntimeError as exc:
            raise ValueError("NNLS failed to converge. Check spectrum and regularization") from exc

    order = np.argsort(f)
    scores = []
    if lam == "auto":
        # Keep endpoints in training so all folds share the same tau grid.
        for power in range(-8, 1):
            weight = 10.0**power
            total = 0.0
            for fold in range(4):
                test = order[1:-1][fold::4]
                train = order[~np.isin(order, test)]
                error = matrix[test] @ solve(train, weight) - z[test]
                total += float(np.vdot(error, error).real)
            scores.append(dict(lam=weight, rmse_ohm=math.sqrt(total/(len(f)-2))))
        lam = min(scores, key=lambda r: (r["rmse_ohm"], -r["lam"]))["lam"]
    fit = solve(order, lam)
    predicted = matrix @ fit
    delta = predicted - (re + 1j*im)
    mass = fit[-count:]
    density = mass / step
    curve = dict(tau_s=tau.tolist(), gamma_ohm_per_ln_tau=density.tolist())
    areas = integrate(curve)
    peaks = [p["tau_s"] for p in areas["peaks"]]
    warnings = []
    if scores and lam in (1e-8, 1.0):
        warnings.append("Selected lambda at search boundary")
    if np.any(im > 0) and not inductance:
        warnings.append("Positive Im Z: this kernel cannot fit inductive contributions")
    if np.diff(np.sort(np.log10(f))).max() > .5:
        warnings.append("Frequency gap above half a decade")
    if mass.sum() and (mass[:4].sum()+mass[-4:].sum()) > .05*mass.sum():
        warnings.append("Boundary mass: Rs and integrated resistance may be biased")
    if not len(peaks):
        warnings.append("No resolved interior peak")
    return dict(lambda_value=lam, cv_scores=scores,
                L_H=float(fit[1]/(2*math.pi*max(f))) if inductance else 0.0,
                Rs_ohm=float(fit[0]), integrated_R_ohm=float(mass.sum()),
                complex_rmse_ohm=float(np.sqrt(np.mean(abs(delta)**2))),
                peak_tau_s=peaks, areas=areas, warnings=warnings,
                distribution=curve,
                reconstruction=dict(f_Hz=f.tolist(), Zreal_ohm=predicted.real.tolist(),
                                    Zimag_ohm=predicted.imag.tolist(),
                                    residual_abs_ohm=abs(delta).tolist()))
