# SPDX-License-Identifier: MIT
"""Fast-branch diffusion alternatives, conditional profiles and grouped prediction."""
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import chi2

from global_ecm import GlobalRQ, FIELDS
from sofc import KB

MODELS = ("RQ", "G", "Ws", "Wo")


def element(kind, jw_tau, n=None):
    """Return unit-amplitude impedance and derivative with respect to ln(tau)."""
    s = np.asarray(jw_tau, complex)
    if kind == "RQ":
        u = s**n
        z = 1/(1+u)
        return z, -n*z*u/(1+u)
    if kind == "G":
        z = 1/np.sqrt(1+s)
        return z, -.5*z*s/(1+s)
    if kind not in ("Ws", "Wo"):
        raise ValueError("Unknown element")
    x = np.sqrt(s)
    # tanh is unity to machine precision in this half-plane.
    h = np.tanh(np.where(x.real > 20, 20.+0j, x))
    v = h if kind == "Ws" else 1/h
    z = v/x
    return z, .5*(1-v*v-z)


def polarization(kind, theta, X, w):
    parts, deriv = [], []
    offset = 0
    for name in (kind, "RQ"):
        b = theta[offset:]
        r = np.exp(X@b[:3])
        s = 1j*w*np.exp(X@b[3:6])
        n = b[6] if name == "RQ" else None
        z, slope = element(name, s, n)
        parts.append(r*z)
        deriv.extend([(r*z)[:, None]*X, (r*slope)[:, None]*X])
        offset += 6
        if name == "RQ":
            deriv.append((r*slope*np.log(s)/n)[:, None])
            offset += 1
    return sum(parts), np.column_stack(deriv)


class Model:
    def __init__(self, grid, kind):
        if kind not in MODELS:
            raise ValueError("Unsupported circuit")
        self.kind = kind
        self.base = GlobalRQ(grid)
        self.split = 7 if kind == "RQ" else 6
        self.names = ["fast_"+k for k in FIELDS[:self.split]]+["slow_"+k for k in FIELDS]
        self.lo, self.hi = [np.r_[v[:self.split], v[7:]] for v in self.base.bounds]
        self.gap = self.split+3
        # Encode slow log time as a fraction of remaining range above fast log time.
        self.lo[self.gap], self.hi[self.gap] = 0, 1

    def physical(self, x):
        theta = x.copy()
        theta[self.gap] = x[3]+(10-x[3])*x[self.gap]
        return theta

    def evaluate(self, x):
        m = self.base
        z, jac = polarization(self.kind, self.physical(x), m.X, m.w)
        jac[:, 3] += (1-x[self.gap])*jac[:, self.gap]
        jac[:, self.gap] *= 10-x[3]
        rs, l = m.project(m.z-z)
        jr, jl = m.project(jac, rs > 0, l > 0)
        jac -= jr[m.idx]+1j*m.w[:, None]*jl[m.idx]
        rs, l = np.maximum(rs, 0), np.maximum(l, 0)
        pred = z+rs[m.idx]+1j*m.w*l[m.idx]
        err = (pred-m.z)*m.weight
        jac *= m.weight[:, None]
        return np.r_[err.real, err.imag], np.vstack([jac.real, jac.imag]), rs, l, pred

    def seeds(self):
        r, tau = self.base.anchor
        for f, ratio in [(.05, .0002), (.2, .01), (.4, .12), (.6, .035), (.3, .7)]:
            a = np.log(tau*ratio)
            fast = [np.log(r*f), .8, .15, a, .9, .1, .68]
            slow = [np.log(r*(1-f)), 1.5, .5, (np.log(tau)-a)/(10-a), 1.7, .5, .88]
            yield np.clip(fast[:self.split]+slow, self.lo, self.hi)

    def solve(self, starts=None, fixed=None):
        free = np.ones(len(self.lo), dtype=bool)
        if fixed is not None:
            j, val = fixed
            if j == self.gap or not self.lo[j] <= val <= self.hi[j]:
                raise ValueError("Invalid fixed coordinate")
            free[j] = False
        solutions = []
        for seed in self.seeds() if starts is None else starts:
            x = seed.copy()
            if fixed is not None:
                x[j] = val
            cache = [None, None]

            def both(y):
                if not np.array_equal(cache[0], y):
                    x[free] = y
                    cache[:] = y.copy(), self.evaluate(x)
                return cache[1]

            opt = least_squares(lambda y: both(y)[0], x[free], jac=lambda y: both(y)[1][:, free],
                                bounds=(self.lo[free], self.hi[free]), max_nfev=450)
            if opt.success:
                x[free] = opt.x
                solutions.append((2*opt.cost, x.copy()))
        if not solutions:
            raise RuntimeError("No converged solution")
        return min(solutions, key=lambda q: q[0])

    def predict(self, x, key, f):
        """Predict absolute Z without reading any target impedance or profiling test intercepts."""
        m = self.base
        c, p = key
        law = np.array([1., (1/(c+273.15)-1/(m.ref[0]+273.15))/KB, -np.log(p/m.ref[1])])
        _, _, r, l, _ = self.evaluate(x)
        A = m.X[m.starts]
        rs = np.exp(law@np.linalg.lstsq(A, np.log(np.maximum(r, 1e-12)), rcond=None)[0])
        inductance = max(0, law@np.linalg.lstsq(A, l, rcond=None)[0])
        w = 2*np.pi*np.asarray(f)
        z, _ = polarization(self.kind, self.physical(x), np.tile(law, (len(w), 1)), w)
        return z+rs+1j*w*inductance


def grouped(grid, kind, axis):
    """Each unique temperature (axis 0) or fraction (axis 1) defines one complete test fold."""
    if axis not in (0, 1) or len({k[axis] for k in grid}) < 3:
        raise ValueError("At least three levels required")
    folds = []
    for level in sorted(set(k[axis] for k in grid)):
        train = {k: v for k, v in grid.items() if k[axis] != level}
        model = Model(train, kind)
        _, x = model.solve()
        scores = []
        for key in sorted(k for k in grid if k[axis] == level):
            f, re, im = np.asarray(grid[key]).T
            pred = model.predict(x, key, f)
            z = re+1j*im
            err = pred-z
            scores.append(dict(temp=key[0], fraction=key[1],
                               relative_pct=float(100*np.linalg.norm(err)/np.linalg.norm(z)),
                               span_pct=float(100*np.sqrt(np.mean(abs(err)**2))/np.ptp(re)),
                               rmse=float(np.sqrt(np.mean(abs(err)**2))),
                               real=pred.real.tolist(), imag=pred.imag.tolist()))
        folds.append(dict(level=level, scores=scores, count=len(scores),
                          extrapolation=bool(level < min(k[axis] for k in train) or
                                             level > max(k[axis] for k in train)),
                          relative_pct=float(np.mean([r["relative_pct"] for r in scores])),
                          span_pct=float(np.mean([r["span_pct"] for r in scores]))))
    return folds


def profile(model, optimum, name, steps=10):
    """Local profile, refitting other parameters and reprojecting Rs and L each time."""
    rss, x = optimum
    j = model.names.index(name)
    if j == model.gap or rss <= 0:
        raise ValueError("Cannot profile transformed slow time or a zero residual")
    n = 2*len(model.base.z)
    threshold = float(chi2.ppf(.95, 1))
    jac = model.evaluate(x)[1]
    var = np.linalg.pinv(jac.T@jac)[j, j]*rss/n
    width = np.clip(2*np.sqrt(max(0., var)), .002, .5)
    center = float(x[j])
    points = [(center, 0.)]
    for sign, bound in [(-1, model.lo[j]), (1, model.hi[j])]:
        prev = x
        last = center
        distance = 0.
        for k in range(steps+60):
            distance += min(width/steps*1.25**max(0, k-steps), max(width/6, .005))
            value = float(np.clip(center+sign*distance, model.lo[j], model.hi[j]))
            if value == last:
                break
            # A second basin can be missed if only the preceding solution is used.
            starts = [prev, x, *list(model.seeds())[::2]]
            trial, prev = model.solve(starts, fixed=(j, value))
            dev = float(n*np.log(trial/rss))
            if dev < -1e-3:
                raise RuntimeError("Profile found a better optimum. Refit with more starts.")
            dev = max(0., dev)
            points.append((value, dev))
            if value == bound or dev >= 12:
                break
            last = value
    points.sort()
    segments = support(points, threshold)
    limits = next(pair for pair in segments if (pair[0] is None or pair[0] <= center)
                  and (pair[1] is None or pair[1] >= center))
    return dict(name=name, estimate=center, limits=limits, segments=segments,
                threshold=threshold, points=points)


def support(points, threshold):
    """All observed subthreshold intervals. None indicates an unresolved endpoint."""
    spans, left = [], None
    for (x, y), (u, v) in zip(points, points[1:]):
        if (y <= threshold) == (v <= threshold):
            continue
        crossing = x+(u-x)*(threshold-y)/(v-y)
        if y <= threshold:
            spans.append([left, crossing])
        else:
            left = crossing
    if points[-1][1] <= threshold:
        spans.append([left, None])
    return spans


def summarize(grid, kind):
    model = Model(grid, kind)
    rss, x = model.solve()
    err, jac, rs, l, pred = model.evaluate(x)
    theta = model.physical(x)
    hits = np.isclose(x, model.lo, atol=1e-6) | np.isclose(x, model.hi, atol=1e-6)
    params = {key: float(v) for key, v in zip(model.names, theta)}
    full = []
    for i, (temp, p) in enumerate(model.base.keys):
        ix = model.base.idx == i
        full.append(dict(temp=temp, fraction=p, rs=float(rs[i]), L=float(l[i]),
                         real=pred.real[ix].tolist(), imag=pred.imag[ix].tolist()))
    folds = {}
    for axis, name in enumerate(("temperature", "oxygen")):
        folds[name] = grouped(grid, kind, axis)
    names = ["fast_m", "slow_m"]
    if kind == "RQ":
        names.append("fast_n")
    # When the ordering constraint is active, separate branch profiles are unreliable.
    profiles = [] if hits[model.gap] else [profile(model, (rss, x), key) for key in names]
    return dict(kind=kind, reference=model.base.ref, params=params,
                active=["time_order" if j == model.gap else model.names[j]
                        for j, hit in enumerate(hits) if hit],
                rank=int(np.linalg.matrix_rank(jac)), fits=full,
                span_pct=float(100*np.sqrt(rss/len(grid))), folds=folds, profiles=profiles)


def analyze(grid):
    if any(len(set(k[j] for k in grid)) < 3 for j in (0, 1)):
        raise ValueError("Need at least three temperatures and three oxygen levels")
    result = {"models": [], "measured": [np.asarray(grid[k]).tolist() for k in sorted(grid)]}
    for kind in MODELS:
        r = summarize(grid, kind)
        print(kind, "active", r["active"], "profiles",
              [(v["name"], v["limits"]) for v in r["profiles"]], flush=True)
        result["models"].append(r)
    return result


if __name__ == "__main__":
    import argparse
    import json
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("report", type=Path)
    parser.add_argument("--prox", action="store_true", help="Verify and read the public PrOx ZIP")
    args = parser.parse_args()
    if args.prox:
        from validate_prox import read
        data = {k: a[a[:, 0] <= 50000] for k, a in read(args.input).items()}
    else:
        from global_ecm import read_manifest
        data = read_manifest(args.input)
    result = analyze(data)
    if args.prox:
        result["source"] = dict(author="Bartłomiej Lemieszek", doi="10.34808/a7qc-sx44",
                                license="CC BY 4.0")
        clipped = {k: a[a[:, 0] <= 10000] for k, a in data.items()}
        for r in result["models"]:
            m = Model(clipped, r["kind"])
            rss, x = m.solve()
            r["cut10k"] = dict(zip(m.names, m.physical(x).tolist()))
            if r["kind"] == "RQ":
                r["cut_profile"] = profile(m, (rss, x), "fast_m")
    args.report.write_text(json.dumps(result, allow_nan=False), encoding="utf8")
