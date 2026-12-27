# SPDX-License-Identifier: MIT
"""Temperature transfer with activated transport and optional DRT regularization."""
import numpy as np

from diffusion import Model, polarization
from drt import drt
from sofc import KB

KINDS = ("RQ", "G", "Ws")
OFFSETS = (0., .1, .2)


def anchors(grid):
    """Use the largest resolved training peak as a soft slow-process target."""
    rows = []
    for key in sorted(grid):
        fit = drt(grid[key], .1, True)
        peaks = fit["areas"]["peaks"]
        if not peaks:
            continue
        peak = max(peaks, key=lambda p: p["R_ohm"])
        rows.append(dict(temp=key[0], fraction=key[1], tau=peak["tau_s"], R=peak["R_ohm"],
                         weight=.5 if fit["warnings"] else 1.,
                         warning=" / ".join(fit["warnings"]) or "None"))
    return rows


class Activated(Model):
    def __init__(self, grid, kind, targets=(), strength=.1):
        super().__init__(grid, kind)
        if kind not in KINDS or not 0 <= strength < np.inf:
            raise ValueError("Check finite-DC circuit or DRT strength")
        m = self.base
        self.tr = np.array([k[0]+273.15 for k in m.keys])/(m.ref[0]+273.15)
        hf = np.array([m.z[m.idx == i][m.w[m.idx == i].argmax()].real
                       for i in range(len(m.keys))])
        if min(hf) <= 0:
            raise ValueError("Positive high-frequency real intercept required")
        self.scale = min(hf)
        self.A = m.X[m.starts, :2]
        self.lo[[1, 4, self.split+1, self.split+4]] = 0.
        self.penalty = []
        for row in targets:
            i = m.keys.index((row["temp"], row["fraction"]))
            self.penalty.append((m.X[m.starts[i]], np.log([row["R"], row["tau"]]),
                                 row["weight"]*strength))

    def evaluate(self, x):
        err, jac, rs, l, pred = super().evaluate(x)
        b = self.physical(x)
        residual = [err]
        blocks = [jac]
        for law, target, weight in self.penalty:
            block = np.zeros((2, len(b)))
            block[0, self.split:self.split+3] = law
            block[1, self.gap:self.gap+3] = law
            residual.append(weight*(block@b-target))
            block[:, 3] += (1-x[self.gap])*block[:, self.gap]
            block[:, self.gap] *= 10-x[3]
            blocks.append(weight*block)
        return np.concatenate(residual), np.vstack(blocks), rs, l, pred

    def transport(self, x, offset):
        if not 0 <= offset < 1:
            raise ValueError("Invalid offset")
        _, _, r, l, _ = self.evaluate(x)
        bg = float(offset*self.scale)
        if min(r) <= bg:
            raise ValueError("Background exceeds fitted Rs")
        y = np.log((r-bg)/self.tr)
        a, e = np.linalg.lstsq(self.A, y, rcond=None)[0]
        if e < 0:
            a, e = y.mean(), 0.
        return dict(background=bg, log_activated_R=a, series_E_eV=e, L=float(l.mean()))

    def predict(self, x, key, f, offset=0.):
        c, p = key
        t, ref = c+273.15, self.base.ref
        law = np.array([1., (1/t-1/(ref[0]+273.15))/KB, -np.log(p/ref[1])])
        s = self.transport(x, offset)
        rs = s["background"]+t/(ref[0]+273.15)*np.exp(s["log_activated_R"]+law[1]*s["series_E_eV"])
        w = 2*np.pi*np.asarray(f)
        z, _ = polarization(self.kind, self.physical(x), np.tile(law, (len(w), 1)), w)
        return z+rs+1j*w*s['L']


def metrics(z, pred, f):
    err = pred-z
    i = np.argmax(f)
    norm = np.linalg.norm
    return dict(relative=float(100*norm(err)/norm(z)),
                shape=float(100*norm(err-err[i].real)/norm(z-z[i].real)),
                imaginary=float(100*norm(err.imag)/norm(z.imag)) if norm(z.imag) else None)


def analyze(grid):
    temps = sorted({t for t, p in grid})
    if len(temps) < 3:
        raise ValueError("Need at least three temperature levels")
    result = dict(scores=[], points=[], parameters=[], targets=[])
    for held in temps+[None]:
        train = {k: v for k, v in grid.items() if k[0] != held}
        test = sorted(k for k in grid if k[0] == held)
        targets = anchors(train)
        fold = "All" if held is None else "Out"+str(held)
        result["targets"].extend(dict(fold=fold, **r) for r in targets)
        predictions = {k: {} for k in test}
        for kind in KINDS:
            if test:
                old = Model(train, kind)
                _, b = old.solve()
                for k in test:
                    predictions[k]["Old"+kind] = old.predict(b, k, np.asarray(grid[k])[:, 0])
            for prefix, prior in [("Phys", []), ("Joint", targets)]:
                model = Activated(train, kind, prior)
                rss, x = model.solve()
                for frac in OFFSETS:
                    name = prefix+kind+str(round(100*frac))
                    hits = np.isclose(x, model.lo) | np.isclose(x, model.hi)
                    result["parameters"].append(dict(fold=fold, model=name, cost=rss,
                        refC=model.base.ref[0], refP=model.base.ref[1], **model.transport(x, frac),
                        bounds=" / ".join(np.array(model.names)[hits]) or "None",
                        **dict(zip(model.names, model.physical(x).tolist()))))
                    for k in test:
                        predictions[k][name] = model.predict(x, k, np.asarray(grid[k])[:, 0], frac)
        for k, values in predictions.items():
            f, re, im = np.asarray(grid[k]).T
            z = re+1j*im
            for prefix in ("Old", "Phys", "Joint"):
                stack = np.array([v for name, v in values.items() if name.startswith(prefix)])
                values[prefix] = stack.mean(axis=0)
            spread = abs(stack-values["Joint"])
            sd = np.sqrt(np.mean(spread**2, axis=0))
            for name, v in values.items():
                result["scores"].append(dict(temp=held, fraction=k[1], model=name, **metrics(z, v, f)))
            # Balanced two-factor decomposition of complex prediction variance.
            cube = stack.reshape(len(KINDS), len(OFFSETS), -1)
            vk = (abs(cube.mean(axis=1)-values["Joint"])**2).mean(axis=0)
            vb = (abs(cube.mean(axis=0)-values["Joint"])**2).mean(axis=0)
            vi = np.maximum(0., sd**2-vk-vb)
            for j, hz in enumerate(f):
                row = dict(temp=held, fraction=k[1], Hz=hz, Re=re[j], Im=im[j], rmsSpread=sd[j],
                           circuitVar=vk[j], backgroundVar=vb[j], interactionVar=vi[j],
                           minRe=min(stack[:, j].real), maxRe=max(stack[:, j].real),
                           minIm=min(stack[:, j].imag), maxIm=max(stack[:, j].imag))
                for name, v in values.items():
                    row[name+"Re"], row[name+"Im"] = v[j].real, v[j].imag
                result["points"].append(row)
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
    args.report.write_text(json.dumps(result, allow_nan=False), encoding="utf8")
