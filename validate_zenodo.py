# SPDX-License-Identifier: MIT
"""Reproduce the public State V benchmark from the original Zenodo archive."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import zipfile

import numpy as np

from drt import drt
from lin_kk import lin_kk

SHA256 = "b9d0b000bd9a90b1e18a1ce1f5763babbd54f2668c9cd902b505bbe46dfda751"


def spectra(path):
    archive = path.read_bytes()
    if hashlib.sha256(archive).hexdigest() != SHA256:
        raise ValueError("Expected the unmodified Zenodo 3633835 EIS data.zip")
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        table = np.loadtxt(io.BytesIO(z.read("EIS data/EIS_state_V_25C01.txt")), skiprows=1)
    for cycle in range(1, 262, 10):
        rows = table[table[:, 1] == cycle, 2:5].copy()
        rows[:, 2] *= -1  # source reports -Im(Z)
        if len(rows) != 60:
            raise ValueError("Incomplete spectrum")
        yield cycle, rows[rows[:, 0].argsort()]


def heldout(train, test, lam):
    result = drt(train, lam, inductance=True)
    curve = result["distribution"]
    tau = np.array(curve["tau_s"])
    mass = np.array(curve["gamma_ohm_per_ln_tau"]) * np.log(tau[1]/tau[0])
    f, re, im = test.T
    z = re + 1j*im
    jw = 2j*np.pi*f
    pred = result["Rs_ohm"] + jw*result["L_H"] + (1/(1+np.outer(jw, tau))) @ mass
    return float(100*np.linalg.norm(z-pred)/np.linalg.norm(z))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    records, series = [], {}
    for cycle, rows in spectra(args.archive):
        test = np.arange(2, len(rows)-1, 5)
        train = np.delete(rows, test, axis=0)
        kk = lin_kk(rows)
        perturbed = rows.copy()
        perturbed[30, 1] += .15*np.linalg.norm(rows[30, 1:])
        spike = lin_kk(perturbed)
        fit = drt(rows, "auto", inductance=True)
        series[cycle] = rows
        records.append(dict(cycle=cycle, kk_rms_pct=kk["rms_pct"], kk_max_pct=kk["max_pct"],
                            kk_worst_Hz=kk["worst_Hz"], spike_rms_pct=spike["rms_pct"],
                            spike_found=bool(spike["worst_Hz"] == rows[30, 0]),
                            elements=kk["elements"], kk_warnings=kk["warnings"],
                            full_lambda=fit["lambda_value"], warnings=fit["warnings"],
                            auto_pct=heldout(train, rows[test], "auto"),
                            fixed_pct=heldout(train, rows[test], .0001)))
    shared = float(np.median([r["full_lambda"] for r in records]))
    medians = {k: float(np.median([r[k] for r in records]))
               for k in ("kk_rms_pct", "spike_rms_pct", "auto_pct", "fixed_pct")}
    print(json.dumps(dict(medians=medians, shared_lambda=shared,
                          wins=sum(r["auto_pct"] < r["fixed_pct"] for r in records),
                          records=records), indent=2, allow_nan=False))
    if args.plot:
        from contour import plot_series
        plot_series(series, args.plot, shared, inductance=True, vmax=.5)


if __name__ == "__main__":
    main()
