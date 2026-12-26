# SPDX-License-Identifier: MIT
"""Local-only analysis of Tafel, single-RC impedance and DRT CSV files."""
import argparse
import csv
import json
import math
import sys
from pathlib import Path
from statistics import fmean

HEADERS = {"tafel": ["j_A_cm2", "eta_V"], "eis": ["f_Hz", "Zreal_ohm", "Zimag_ohm"]}


def read_csv(path, kind):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, strict=True)
        header = next(rows, None)
        if header != HEADERS[kind]:
            raise ValueError("Expected header: " + ",".join(HEADERS[kind]))
        data = []
        for row in rows:
            if len(row) != len(header):
                raise ValueError(f"Incorrect column count at line {rows.line_num}")
            numbers = tuple(map(float, row))
            if not all(map(math.isfinite, numbers)):
                raise ValueError(f"Non-finite value at line {rows.line_num}")
            data.append(numbers)
        return data


def tafel(rows, lower, upper):
    """OLS of signed overpotential against log10(abs(j)) in a fixed window."""
    if not (0 < lower < upper < math.inf):
        raise ValueError("Use positive, increasing |j| limits in A/cm²")
    selected = [(j, eta) for j, eta in rows if lower <= abs(j) <= upper]
    if len({abs(j) for j, _ in selected}) < 3:
        raise ValueError("Need at least three distinct current magnitudes in the window")
    if len({j > 0 for j, _ in selected}) != 1:
        raise ValueError("Use a single current branch per fit")
    x = [math.log10(abs(j)) for j, _ in selected]
    y = [eta for _, eta in selected]
    xm, ym = fmean(x), fmean(y)
    xx = sum((a-xm)**2 for a in x)
    yy = sum((b-ym)**2 for b in y)
    if not xx or not yy:
        raise ValueError("Insufficient variation for regression")
    slope = sum((a-xm)*(b-ym) for a, b in zip(x, y)) / xx
    offset = ym - slope*xm
    rss = sum((b-offset-slope*a)**2 for a, b in zip(x, y))
    return dict(n=len(x), slope_mV_dec=1000*slope, intercept_V=offset,
                decades=max(x)-min(x), r_squared=1-rss/yy,
                rmse_mV=1000*math.sqrt(rss/len(x)))


def eis(rows):
    """Fit Rs + Rct/(1 + i omega tau) with equal weight per complex sample."""
    if len({f for f, _, _ in rows}) < 5 or any(f <= 0 for f, _, _ in rows):
        raise ValueError("Need at least five distinct positive frequencies")
    if all(im >= 0 for _, _, im in rows):
        raise ValueError("Expected signed imaginary impedance, not -Zimag")
    omega = [2*math.pi*f for f, _, _ in rows]
    z = [complex(re, im) for _, re, im in rows]
    zr = fmean(v.real for v in z)

    def solve(log_tau):
        # At fixed tau the two resistances enter linearly.
        h = [1/(1+1j*w*math.exp(log_tau)) for w in omega]
        hr = fmean(q.real for q in h)
        den = sum(abs(q-hr)**2 for q in h)
        rct = sum(((v-zr)*(q-hr).conjugate()).real for v, q in zip(z, h))/den
        rs = zr - rct*hr
        error = sum(abs(v-rs-rct*q)**2 for v, q in zip(z, h))
        return error, rs, rct

    lo, hi = -math.log(max(omega)), -math.log(min(omega))
    grid = [lo + (hi-lo)*k/120 for k in range(121)]
    i = min(range(len(grid)), key=lambda k: solve(grid[k])[0])
    if i in (0, 120):
        raise ValueError("No resolved interior time constant. Check frequency coverage")
    a, b = grid[i-1], grid[i+1]
    for _ in range(75):
        left, right = (2*a+b)/3, (a+2*b)/3
        if solve(left)[0] < solve(right)[0]:
            b = right
        else:
            a = left
    t = (a+b)/2
    error, rs, rct = solve(t)
    if rs < 0 or rct <= 0:
        raise ValueError("Nonphysical resistance. Check model and sign convention")
    return dict(n=len(rows), Rs_ohm=rs, Rct_ohm=rct, C_F=math.exp(t)/rct,
                peak_Hz=math.exp(-t)/(2*math.pi), complex_rmse_ohm=math.sqrt(error/len(z)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    modes = p.add_subparsers(dest="kind", required=True)
    for name in (*HEADERS, "drt", "kk"):
        sub = modes.add_parser(name)
        sub.add_argument("csv", type=Path)
        if name == "tafel":
            group = sub.add_mutually_exclusive_group(required=True)
            group.add_argument("--window", nargs=2, type=float, metavar=("MIN", "MAX"))
            group.add_argument("--auto", action="store_true")
            sub.add_argument("--min-points", type=int)
            sub.add_argument("--min-decades", type=float)
            sub.add_argument("--min-r2", type=float)
            sub.add_argument("--max-rmse-mv", type=float)
            sub.add_argument("--max-drift", type=float)
        if name in ("drt", "kk"):
            sub.add_argument("--plot", type=Path)
        if name == "kk":
            sub.add_argument("--elements", type=int)
            sub.add_argument("--capacitance", action="store_true")
        if name == "drt":
            sub.add_argument("--sensitivity", action="store_true")
            sub.add_argument("--inductance", action="store_true")
            sub.add_argument("--lambda", dest="lam", type=lambda s: s if s == "auto" else float(s), default=.0001)
            sub.add_argument("--distribution-csv", action="store_true",
                             help="Write only tau and density to stdout; diagnostics to stderr")
    args = p.parse_args()
    try:
        rows = read_csv(args.csv, "eis" if args.kind in ("drt", "kk") else args.kind)
        if args.kind == "drt":
            from drt import drt
            values = drt(rows, args.lam, args.inductance)
            if args.sensitivity or args.plot:
                from peaks import sensitivity
                values["sensitivity"] = sensitivity(rows, values, args.inductance)
            if args.plot:
                from diagnostics import plot_drt
                plot_drt(values, args.plot)
            if args.distribution_csv:
                curve = values.pop("distribution")
                values.pop("reconstruction")
                print(json.dumps(values, allow_nan=False), file=sys.stderr)
                writer = csv.writer(sys.stdout, lineterminator="\n")
                writer.writerow(curve.keys())
                writer.writerows(zip(*curve.values()))
                return
        elif args.kind == "kk":
            from lin_kk import lin_kk
            values = lin_kk(rows, args.elements, args.capacitance)
            if args.plot:
                from diagnostics import plot_kk
                plot_kk(values, args.plot)
        elif args.kind == "eis":
            values = eis(rows)
        else:
            options = {k: v for k, v in vars(args).items()
                       if k.startswith(("min_", "max_")) and v is not None}
            if args.auto:
                from screening import screen
                info = screen(rows, **options)
                values = {**tafel(rows, *info["window_A_cm2"]), **info}
            else:
                if options:
                    p.error("thresholds require --auto")
                values = tafel(rows, *args.window)
        print(json.dumps(values, indent=2, allow_nan=False))
    except (ImportError, ValueError, ArithmeticError, OSError, csv.Error) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
