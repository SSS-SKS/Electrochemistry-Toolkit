# SPDX-License-Identifier: MIT
"""Global Bayesian inference for high-frequency referenced complex arcs."""
import numpy as np
from scipy.optimize import least_squares
from scipy.special import expit
from scipy.stats import norm

from sofc import KB


def arc(a):
    f, re, im = np.asarray(a, float).T
    if (not np.isfinite([f, re, im]).all() or len(f) < 12 or min(f) <= 0
            or len(set(f)) != len(f) or np.ptp(re) <= 0):
        raise ValueError("Need >=12 distinct positive frequencies and finite, varying real data")
    return re-re[f.argmax()]+1j*im


class ArcModel:
    """One or two RQ branches. The last includes optional pressure random effects."""

    def __init__(self, train, branches=2, noise=.08, group_sd=.14):
        if branches not in (1, 2) or not 0 < noise < 1 or not 0 <= group_sd < 2:
            raise ValueError("Check branches, relative noise and group SD")
        keys = sorted(train)
        t, p = np.array(keys, float).T
        if (len(set(t)) < 2 or min(t) <= -273.15 or not np.isfinite([t, p]).all()
                or min(p) <= 0 or max(p) > 1):
            raise ValueError("Invalid temperature or pressure grid")
        self.t0, self.p0 = float(np.median(t)), float(np.median(p))
        self.pressures = sorted(set(p))
        self.branches = branches
        self.noise = noise
        self.grouped = len(self.pressures) > 1 and group_sd > 0
        self.width = 3 if len(self.pressures) > 1 else 2
        self.step = 2*self.width+1
        laws = np.array([self.law(k) for k in keys])
        if np.linalg.matrix_rank(laws) < self.width:
            raise ValueError("Confounded temperature and pressure")
        fs = [np.asarray(train[k])[:, 0] for k in keys]
        zs = [arc(train[k]) for k in keys]
        self.z = np.concatenate(zs)
        self.f = np.concatenate(fs)
        self.ix = np.repeat(np.arange(len(keys)), list(map(len, fs)))
        self.ref = np.cumsum([0]+list(map(len, fs[:-1])))+[f.argmax() for f in fs]
        self.X = laws[self.ix]
        self.weight = np.repeat([np.sqrt(10)/noise/np.linalg.norm(z) for z in zs], list(map(len, fs)))
        self.pi = np.array([self.pressures.index(k[1]) for k in keys])[self.ix]
        r = np.median([np.ptp(z.real) for z in zs])
        tau = np.median([1/(2*np.pi*f[z.imag.argmin()]) for z, f in zip(zs, fs)])
        names, mu, sd = [], [], []
        for i in range(branches):
            fast = i < branches-1
            for name, v, e in [("R", r*(.2 if fast else .8), 1.4),
                               ("tau", tau*(.02 if fast else 1), 1.4)]:
                names.extend([f"b{i}_log_{name}", f"b{i}_E_{name}_eV"])
                mu.extend([np.log(v), e])
                sd.extend([3., .8])
                if self.width == 3:
                    names.append(f"b{i}_m_{name}")
                    mu.append(.35)
                    sd.append(.5)
            names.append(f"b{i}_logit")
            mu.append(1.5)
            sd.append(1.4)
        if self.grouped:
            for label in ["R", "tau"]:
                for pressure in self.pressures:
                    names.append(f"offset_{label}_{pressure:g}")
                    mu.append(0.)
                    sd.append(group_sd)
        names.append("log_L")
        self.names = names
        self.mu = np.array(mu+[np.log(3e-7)])
        self.sd = np.array(sd+[2.])

    def law(self, key):
        t, p = key
        return [1., (1/(t+273.15)-1/(self.t0+273.15))/KB, -np.log(p/self.p0)][:self.width]

    def response(self, b, f, X, idx, ref, pi):
        jw = 2j*np.pi*f
        out = jw*np.exp(b[-1])
        J = np.zeros((len(f), len(b)), complex)
        J[:, -1] = out
        rows = np.arange(len(f))
        for i in range(self.branches):
            j = i*self.step
            k = j+self.width
            h = k+self.width
            lr, lt = X@b[j:k], X@b[k:h]
            random = self.grouped and i == self.branches-1
            if random:
                a = h+1+pi
                c = a+len(self.pressures)
                lr += b[a]
                lt += b[c]
            v = expit(b[h])
            n = .3+.7*v
            log_s = np.log(jw)+lt
            u = np.exp(n*log_s)
            z = np.exp(lr)/(1+u)
            d = -z*u/(1+u)
            out += z
            J[:, j:k] = z[:, None]*X
            J[:, k:h] = (d*n)[:, None]*X
            J[:, h] = d*log_s*.7*v*(1-v)
            if random:
                J[rows, a], J[rows, c] = z, d*n
        return out-out[ref[idx]].real, J-J[ref[idx]].real

    def objective(self, b):
        z, J = self.response(b, self.f, self.X, self.ix, self.ref, self.pi)
        err = (z-self.z)*self.weight
        J *= self.weight[:, None]
        return (np.r_[err.real, err.imag, (b-self.mu)/self.sd],
                np.vstack([J.real, J.imag, np.diag(1/self.sd)]))

    def fit(self):
        solutions = []
        for delta in ([0, -4, 3] if self.branches == 2 else [0]):
            seed = self.mu.copy()
            seed[self.width] += delta
            opt = least_squares(lambda x: self.objective(x)[0], seed,
                                jac=lambda x: self.objective(x)[1], max_nfev=450)
            if opt.success:
                solutions.append(opt)
        if not solutions:
            raise RuntimeError("No converged MAP solution")
        sol = min(solutions, key=lambda s: s.cost)
        self.b = sol.x
        self.cov = np.linalg.inv(sol.jac.T@sol.jac)
        return self

    def predict(self, key, f):
        f = np.asarray(f, float)
        if (key[1] not in self.pressures or not np.isfinite(key[0]) or key[0] <= -273.15
                or f.ndim != 1 or not len(f) or not np.isfinite(f).all() or min(f) <= 0):
            raise ValueError("Expected a known pressure and positive frequencies")
        X = np.tile(self.law(key), (len(f), 1))
        idx = np.zeros(len(f), int)
        z, J = self.response(self.b, f, X, idx, np.array([f.argmax()]),
                             idx+self.pressures.index(key[1]))
        # Linearized posterior, with a separate plug-in discrepancy for a new observation.
        scale = self.noise*np.sqrt(np.mean(abs(z)**2))
        bands = []
        for mat in (J.real, J.imag):
            var = np.maximum(0., ((mat@self.cov)*mat).sum(axis=1))
            bands.append(norm.ppf(.975)*np.sqrt(var+scale**2))
        bands[0][f.argmax()] = 0.
        return z, *bands


def validate(grid, label, noise=.08):
    rows, points, params = [], [], []
    temps = sorted(set(t for t, p in grid))
    if len(temps) < 3:
        raise ValueError("At least three temperatures required")
    for held in temps+[None]:
        train = {k: v for k, v in grid.items() if k[0] != held}
        model = ArcModel(train, noise=noise).fit()
        for name, val, sd in zip(model.names, model.b, np.sqrt(model.cov.diagonal())):
            params.append(dict(series=label, fold="All" if held is None else f"Out{held}",
                               refC=model.t0, refP=model.p0, parameter=name, MAP=val, SD=sd,
                               low=val-1.959964*sd, high=val+1.959964*sd))
        if held is None:
            break
        plain = ArcModel(train, 2, noise, 0.).fit() if model.grouped else model
        base = ArcModel(train, 1, noise, 0.).fit()
        for key in sorted(k for k in grid if k[0] == held):
            f = np.asarray(grid[key])[:, 0]
            pred, wr, wi = model.predict(key, f)
            pooled = plain.predict(key, f)[0]
            simple = base.predict(key, f)[0]
            z = arc(grid[key])
            err = pred-z
            real = abs(err.real) <= wr
            real[f.argmax()] = True
            imag = abs(err.imag) <= wi
            ids = dict(series=label, temp=held, group=key[1])
            scale = 100/np.linalg.norm(z)
            rows.append(dict(**ids, single=scale*np.linalg.norm(simple-z),
                             double=scale*np.linalg.norm(err), pooled=scale*np.linalg.norm(pooled-z),
                             coverRe=100*(real.sum()-1)/(len(f)-1), coverIm=100*imag.mean(),
                             outside=int(held in (temps[0], temps[-1]))))
            for j, hz in enumerate(f):
                points.append(dict(**ids, Hz=hz, real=z[j].real, negIm=-z[j].imag,
                                   fitRe=pred[j].real, fitNegIm=-pred[j].imag,
                                   halfRe=wr[j], halfIm=wi[j], singleRe=simple[j].real,
                                   singleNegIm=-simple[j].imag))
    return dict(scores=rows, points=points, parameters=params)
