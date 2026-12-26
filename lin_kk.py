# SPDX-License-Identifier: MIT
"""Modulus-weighted complex linear Kramers-Kronig consistency diagnostic."""


def lin_kk(rows, elements=None, capacitance=False):
    try:
        import numpy as np
    except ImportError as exc:
        raise ValueError("Install NumPy for Lin-KK") from exc
    a = np.asarray(rows, dtype=float)
    if a.ndim != 2 or a.shape[1] != 3 or len(a) < 12 or not np.isfinite(a).all():
        raise ValueError("Need at least 12 finite frequency, real, imaginary triples")
    f, re, im = a.T
    z = re + 1j*im
    if min(f) <= 0 or len(set(f)) != len(f) or np.any(abs(z) == 0):
        raise ValueError("Need distinct positive frequencies and nonzero impedance")
    limit = min(50, len(f)-3)
    if elements is not None and not 1 <= elements <= limit:
        raise ValueError(f"elements must be in 1..{limit}")
    w = 2*np.pi*f
    base = [np.ones(len(f)), 1j*w]
    if capacitance:
        base.append(1/(1j*w))
    target = np.r_[re/abs(z), im/abs(z)]
    history = []
    warnings = []
    for m in ([elements] if elements else range(1, limit+1)):
        tau = np.geomspace(1/max(w), 1/min(w), m) if m > 1 else [1/np.exp(np.mean(np.log(w)))]
        kernel = 1/(1+1j*np.outer(w, tau))
        model = np.column_stack([*base, kernel])
        weighted = model / abs(z[:, None])
        design = np.vstack((weighted.real, weighted.imag))
        scale = np.linalg.norm(design, axis=0)
        coef, _, rank, _ = np.linalg.lstsq(design/scale, target, rcond=None)
        coef /= scale
        rc = coef[-m:]
        positive = rc[rc > 0].sum()
        mu = float(1 + rc[rc < 0].sum()/positive) if positive else None
        history.append(dict(elements=m, mu=mu))
        if mu is not None and mu <= .85:
            break
    if rank < len(coef):
        warnings.append("Rank deficient basis")
    if mu is None:
        warnings.append("No positive RC mass, mu undefined")
    elif elements is None and mu > .85:
        warnings.append("Element limit reached before mu crossing")
    if elements is None and m < 2*np.log10(max(f)/min(f)):
        warnings.append("Sparse RC grid: compare fixed element counts before interpreting residuals")
    pred = model @ coef
    residual = 100*(z-pred)/abs(z)
    return dict(elements=m, mu=mu, sweep=history, warnings=warnings,
                rms_pct=float(np.sqrt(np.mean(abs(residual)**2))),
                max_pct=float(max(abs(residual))), worst_Hz=float(f[np.argmax(abs(residual))]),
                reconstruction=dict(f_Hz=f.tolist(), Zreal_ohm=pred.real.tolist(),
                                    Zimag_ohm=pred.imag.tolist(),
                                    residual_real_pct=residual.real.tolist(),
                                    residual_imag_pct=residual.imag.tolist()))
