# SPDX-License-Identifier: MIT
"""A shared RQ posterior for complex EIS and its analytic DRT."""
import numpy as np
from scipy.optimize import least_squares
from scipy.special import expit

from drt import drt


def physical(x):
    a = x[..., 2:].reshape(*x.shape[:-1], -1, 3)
    return np.exp(a[..., 0]), np.exp(a[..., 1]), .3+.695*expit(a[..., 2])


def response(x, f):
    r, tau, n = physical(x)
    jw = 2j*np.pi*np.asarray(f)
    parts = r[..., None]/(1+(jw*tau[..., None])**n[..., None])
    return np.exp(x[..., :1])+jw*np.exp(x[..., 1:2])+parts.sum(axis=-2)


def density(x, times):
    """Resistance per natural-log time. Integral of each branch equals R."""
    r, tau, n = [v[..., None] for v in physical(x)]
    u = n*(np.log(times)-np.log(tau))
    return r*np.sin(np.pi*n)/(2*np.pi*(np.cosh(u)+np.cos(np.pi*n)))


def interval(a):
    return np.percentile(a, [2.5, 50, 97.5], axis=0).tolist()


def infer(rows, branches=2, noise=.01, draws=1000, seed=42):
    if branches not in (1, 2, 3) or not .0001 <= noise <= .2 or not 100 <= draws <= 5000:
        raise ValueError("Use 1–3 branches, noise 0.0001–0.2 and 100–5000 draws")
    a = np.asarray(rows, float)
    if a.ndim != 2 or a.shape[1] != 3 or not 12 <= len(a) <= 2000 or not np.isfinite(a).all():
        raise ValueError("Expected 12–2000 finite frequency, real and imaginary triples")
    a = a[np.argsort(-a[:, 0])]
    f, re, im = a.T
    span = np.ptp(re)
    if span <= 0 or f.min() < 1e-10 or f.max() > 1e13:
        raise ValueError("Check frequency units and real impedance span")
    reference = drt(a, .1, True)
    z = re+1j*im
    t = 1/(2*np.pi*f[im.argmin()])
    rs = max(min(re), span*.001)
    scale = noise*span
    prior = np.log([rs, span/(2*np.pi*f.max())*.01]).tolist()
    for _ in range(branches):
        prior.extend([np.log(span/branches), np.log(t), 1.])
    prior = np.array(prior)
    sd = np.array([3., 4.]+[2., 5., 1.8]*branches)

    def cost(x):
        e = (response(x, f)-z)/scale
        return np.r_[e.real, e.imag, (x-prior)/sd]

    fits = []
    for gap in [1., 3., 6., 10.][:1 if branches == 1 else 4]:
        start = prior.copy()
        start[3::3] -= np.arange(branches-1, -1, -1)*gap
        fit = least_squares(cost, start, max_nfev=500)
        if fit.success:
            fits.append(fit)
    if not fits:
        raise RuntimeError("No converged solution")
    fit = min(fits, key=lambda opt: opt.cost)
    cov = np.linalg.inv(fit.jac.T@fit.jac)
    samples = np.random.default_rng(seed).multivariate_normal(fit.x, cov, size=draws)
    blocks = samples[:, 2:].reshape(draws, branches, 3)
    order = np.argsort(blocks[:, :, 1], axis=1)
    samples[:, 2:] = np.take_along_axis(blocks, order[..., None], axis=1).reshape(draws, -1)
    times = np.geomspace(.1/(2*np.pi*f.max()), 10/(2*np.pi*f.min()), 601)
    parts = density(samples, times)
    r, tau, n = physical(samples)
    processes = []
    warnings = list(reference["warnings"])
    for j in range(branches):
        inside = (tau[:, j]*2*np.pi*f.min() <= 1) & (tau[:, j]*2*np.pi*f.max() >= 1)
        processes.append(dict(R=interval(r[:, j]), tau=interval(tau[:, j]),
                              n=interval(n[:, j]), in_band=float(inside.mean()),
                              density=interval(parts[:, j])))
        if inside.mean() < .95:
            warnings.append(f"P{j+1}: time center may lie outside the measured band")
        if j and processes[j-1]["tau"][2] >= processes[j]["tau"][0]:
            warnings.append(f"P{j} / P{j+1}: overlapping time intervals")
    pred = response(fit.x, f)
    return dict(f=f.tolist(), re=re.tolist(), im=im.tolist(), fit_re=pred.real.tolist(),
                fit_im=pred.imag.tolist(), noise=noise, draws=draws, seed=seed,
                rms_pct=float(100*np.sqrt(np.mean(abs(pred-z)**2))/span),
                Rs=interval(np.exp(samples[:, 0])), L=interval(np.exp(samples[:, 1])),
                times=times.tolist(), total=interval(parts.sum(axis=1)), processes=processes,
                reference=reference["distribution"], warnings=warnings)
