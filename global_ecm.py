# SPDX-License-Identifier: MIT
"""Fit shared RQ response laws directly to a grid of complex impedance spectra."""
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import linregress, t

from drt import drt
from series import track
from sofc import KB

FIELDS = ["log_R", "E_R_eV", "m", "log_tau", "E_tau_eV", "q", "n"]


def orders(grid, lam=.1, gate=.45):
    """Integrate nonoverlapping DRT peaks, then match within each isotherm."""
    out = []
    for temp in sorted(set(c for c, p in grid)):
        ps = sorted(p for c, p in grid if c == temp)
        fits = [drt(grid[temp, p], lam, True) for p in ps]
        groups = track([f["areas"]["peaks"] for f in fits], gate)
        tracks = []
        for label in sorted({b["id"] for g in groups for b in g}):
            pts = [(p, b) for p, g in zip(ps, groups) for b in g if b["id"] == label]
            r = dict(id=label, p=[p for p, b in pts], R=[b["R_ohm"] for p, b in pts],
                     tau=[b["tau_s"] for p, b in pts], complete=len(pts) == len(ps))
            if len(pts) < 3 or any(b["ambiguous"] for p, b in pts):
                r["excluded"] = "ambiguous or <3 pressures"
            else:
                fit = linregress(np.log(r["p"]), np.log(r["R"]))
                r.update(m=float(-fit.slope), r2=float(fit.rvalue**2),
                         half95=float(t.ppf(.975, len(pts)-2)*fit.stderr),
                         fitted=np.exp(fit.intercept+fit.slope*np.log(r["p"])).tolist())
            tracks.append(r)
        complete = [r for r in tracks if r["complete"] and "m" in r]
        main = max(complete, key=lambda r: np.median(r["R"]), default=None)
        out.append(dict(temp=temp, tracks=tracks, dominant=main["id"] if main else None,
                        warnings=[f["warnings"] for f in fits]))
    return out


class GlobalRQ:
    """Profile nonnegative local Rs and L analytically. Optimize shared log laws."""

    def __init__(self, grid, branches=2):
        self.keys = sorted(grid)
        if branches not in (1, 2):
            raise ValueError("Supported branch counts: 1, 2")
        self.branches = branches
        c, p = np.array(self.keys, float).T
        if (not np.isfinite([c, p]).all() or min(c) <= -273.15 or min(p) <= 0 or max(p) > 1
                or len(set(c)) < 2 or len(set(p)) < 2):
            raise ValueError("Need a temperature and oxygen grid with 0 < fraction <= 1")
        self.ref = (float(np.median(c)), float(np.median(p)))
        law = np.column_stack([np.ones(len(c)), (1/(c+273.15)-1/(self.ref[0]+273.15))/KB,
                               -np.log(p/self.ref[1])])
        if np.linalg.matrix_rank(law) < 3:
            raise ValueError("Confounded temperature and oxygen fraction")
        rows = [np.asarray(grid[key], float) for key in self.keys]
        for a in rows:
            if (a.ndim != 2 or a.shape[1] != 3 or len(a) < 12 or not np.isfinite(a).all()
                    or min(a[:, 0]) <= 0 or len(np.unique(a[:, 0])) != len(a)):
                raise ValueError("Use at least 12 finite triples and distinct positive frequencies")
        self.size = np.array(list(map(len, rows)))
        self.idx = np.repeat(np.arange(len(rows)), self.size)
        self.starts = np.r_[0, np.cumsum(self.size)[:-1]]
        self.X = law[self.idx]
        f, re, im = np.vstack(rows).T
        self.z = re+1j*im
        self.w = 2*np.pi*f
        self.logjw = np.log(1j*self.w)
        self.w2 = self.total(self.w**2)
        # Equal weight per condition in units of its measured real-axis span.
        scale = np.array([np.ptp(a[:, 1]) for a in rows])
        if min(scale) <= 0:
            raise ValueError("Zero real-axis span")
        self.weight = (1/(scale*np.sqrt(self.size)))[self.idx]
        self.bounds = (np.tile([-20, -2, -3, -24, -2, -3, .3], branches),
                       np.tile([20, 4, 3, 10, 4, 3, 1.], branches))
        k = np.argmin(np.linalg.norm(law[:, 1:], axis=1))
        self.anchor = (scale[k], 1/(2*np.pi*rows[k][rows[k][:, 2].argmin(), 0]))

    def total(self, a):
        return np.add.reduceat(a, self.starts, axis=0)

    def project(self, a, rs_mask=1, l_mask=1):
        r = (self.total(a.real).T/self.size*rs_mask).T
        l = (self.total((a.imag.T*self.w).T).T/self.w2*l_mask).T
        return r, l

    def evaluate(self, theta, z):
        model = np.zeros_like(self.z)
        columns = []
        for b in theta.reshape(-1, 7):
            r = np.exp(self.X@b[:3])
            logwt = self.logjw+self.X@b[3:6]
            u = np.exp(b[6]*logwt)
            part = r/(1+u)
            model += part
            slope = -part*u/(1+u)
            columns += [part[:, None]*self.X, (b[6]*slope)[:, None]*self.X,
                        (slope*logwt)[:, None]]
        r, l = self.project(z-model)
        jac = np.column_stack(columns)
        jr, jl = self.project(jac, r > 0, l > 0)
        jac -= jr[self.idx]+1j*self.w[:, None]*jl[self.idx]
        r, l = np.maximum(r, 0), np.maximum(l, 0)
        pred = model+r[self.idx]+1j*self.w*l[self.idx]
        err = (pred-z)*self.weight
        mat = jac*self.weight[:, None]
        return np.r_[err.real, err.imag], np.vstack([mat.real, mat.imag]), pred, r, l

    def solve(self, z, start=None):
        r, tau = self.anchor
        seeds = []
        if start is not None:
            seeds.append(start)
        else:
            for frac, ratio in [(.2, .01), (.1, .001), (.4, .12), (.6, .035)]:
                seed = [np.log(r*frac), .8, .15, np.log(tau*ratio), .9, .1, .68]
                if self.branches == 1:
                    seed = []
                    frac = 0
                seed += [np.log(r*(1-frac)), 1.5, .5, np.log(tau), 1.7, .5, .88]
                seeds.append(seed)
        opts = []
        for seed in seeds:
            cache = [None, None]

            def both(x):
                if not np.array_equal(cache[0], x):
                    cache[:] = x.copy(), self.evaluate(x, z)
                return cache[1]

            opt = least_squares(lambda x: both(x)[0], np.clip(seed, *self.bounds),
                                jac=lambda x: both(x)[1], bounds=self.bounds, max_nfev=300)
            if opt.success:
                opts.append(opt)
        if not opts:
            raise RuntimeError("No converged global fit")
        best = min(opts, key=lambda v: v.cost)
        b = best.x.reshape(-1, 7)
        return b[np.argsort(b[:, 3])].ravel()

    def report(self, draws=300, seed=42):
        if draws < 100:
            raise ValueError("Use at least 100 bootstrap draws")
        x = self.solve(self.z)
        err, jac, pred, rs, ls = self.evaluate(x, self.z)
        norm = np.linalg.norm(jac, axis=0)
        scaled = jac/np.where(norm > 0, norm, 1.)
        singular = np.linalg.svd(scaled, compute_uv=False)
        rank = int(np.linalg.matrix_rank(scaled))
        rng = np.random.default_rng(seed)
        samples, local, hits = [], [], []
        for _ in range(draws):
            # Both residual components of a frequency share one wild multiplier.
            z = pred+(self.z-pred)*rng.choice([-1, 1], len(pred))
            try:
                b = self.solve(z, x)
            except RuntimeError:
                continue
            samples.append(b)
            hits.append(np.isclose(b, self.bounds[0]) | np.isclose(b, self.bounds[1]))
            _, _, _, rb, lb = self.evaluate(b, z)
            local.append(np.column_stack((rb, lb)))
        if len(samples) < .9*draws:
            raise RuntimeError("More than 10% of bootstrap fits failed")
        samples = np.asarray(samples)
        low, high = np.percentile(samples, [2.5, 97.5], axis=0)
        lo, hi = np.percentile(local, [2.5, 97.5], axis=0)
        names = [f"B{i+1}_{k}" for i in range(self.branches) for k in FIELDS]
        params = [dict(name=name, estimate=float(v), low=float(a), high=float(b), bound_fraction=float(h))
                  for name, v, a, b, h in zip(names, x, low, high, np.mean(hits, axis=0))]
        centered = samples-samples.mean(axis=0)
        centered /= np.maximum(np.linalg.norm(centered, axis=0), 1e-15)
        corr = centered.T@centered
        conditions = []
        for i, (temp, p) in enumerate(self.keys):
            ix = self.idx == i
            law = self.X[self.starts[i]]
            branches = []
            for k, b in enumerate(x.reshape(-1, 7)):
                item = {}
                for key, j in [("R", 0), ("tau", 3)]:
                    vals = np.exp(samples[:, 7*k+j:7*k+j+3]@law)
                    item[key] = [float(np.exp(b[j:j+3]@law)), *np.percentile(vals, [2.5, 97.5]).tolist()]
                log_q = (samples[:, 7*k+6]*(samples[:, 7*k+3:7*k+6]@law)
                         - samples[:, 7*k:7*k+3]@law)
                item["Q"] = [item["tau"][0]**b[6]/item["R"][0],
                             *np.percentile(np.exp(log_q), [2.5, 97.5]).tolist()]
                branches.append(item)
            overlap = len(branches) == 2 and branches[0]["tau"][2] >= branches[1]["tau"][1]
            conditions.append(dict(temp=temp, p=p, n=int(ix.sum()), branches=branches,
                                   overlap=bool(overlap), Rs=[float(rs[i]), float(lo[i, 0]), float(hi[i, 0])],
                                   L=[float(ls[i]), float(lo[i, 1]), float(hi[i, 1])],
                                   rms_span_pct=float(100*np.linalg.norm((pred-self.z)[ix]*self.weight[ix])),
                                   real=pred.real[ix].tolist(), imag=pred.imag[ix].tolist()))
        return dict(reference=self.ref, params=params, correlations=corr.tolist(), rank=rank,
                    condition=float(singular[0]/singular[-1]) if rank == len(x) else None,
                    singular_values=singular.tolist(), draws=draws, seed=seed, valid=len(samples),
                    conditions=conditions, rms_span_pct=float(100*np.linalg.norm(err)/np.sqrt(len(rs))))

def heldout(grid, branches):
    train, tests = {}, {}
    for key, a in grid.items():
        a = a[a[:, 0].argsort()]
        ix = np.arange(2, len(a)-1, 5)
        train[key], tests[key] = np.delete(a, ix, axis=0), a[ix]
    m = GlobalRQ(train, branches)
    x = m.solve(m.z)
    _, _, _, rs, ls = m.evaluate(x, m.z)
    errors = []
    for i, key in enumerate(m.keys):
        law = m.X[m.starts[i]]
        f, re, im = tests[key].T
        jw = 2j*np.pi*f
        z = rs[i]+jw*ls[i]
        for b in x.reshape(-1, 7):
            z += np.exp(law@b[:3])/(1+(jw*np.exp(law@b[3:6]))**b[6])
        errors.append(float(np.mean(abs(z-(re+1j*im))**2)/np.ptp(train[key][:, 1])**2))
    return float(100*np.sqrt(np.mean(errors)))


def analyze_grid(grid, draws=300, seed=42):
    model = GlobalRQ(grid)
    report = model.report(draws, seed)
    report["measured"] = [grid[k].tolist() for k in model.keys]
    report["orders"] = orders(grid)
    report["sensitivity"] = {str(lam): orders(grid, lam) for lam in (.03, .3)}
    report["holdout_pct"] = [heldout(grid, n) for n in (1, 2)]
    return report


def read_manifest(path):
    import csv
    from series import load

    grid = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != ["temp_C", "oxygen_fraction", "file"]:
            raise ValueError("Expected temp_C,oxygen_fraction,file")
        for row in reader:
            key = (float(row["temp_C"]), float(row["oxygen_fraction"]))
            if key in grid:
                raise ValueError("One spectrum per condition required")
            grid[key] = np.asarray(load(path.parent/row["file"]), float)
    return grid


if __name__ == "__main__":
    import argparse
    import json
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--draws", type=int, default=300)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    grid = read_manifest(args.manifest)
    print(json.dumps(analyze_grid(grid, args.draws, args.seed), allow_nan=False))
