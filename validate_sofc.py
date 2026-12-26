# SPDX-License-Identifier: MIT
"""Reproduce the LSCrMn-SDC nanocomposite benchmark from Zenodo 7060116."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import subprocess

import numpy as np

from sofc import analyze, arrhenius, joint, fit_ecm


def member(path, name):
    return io.BytesIO(subprocess.check_output(["tar", "-xOf", str(path), name]))


def heldout(temps, rows, beta):
    # Keep frequency limits, omit every fifth interior complex pair.
    rows = [a[a[:, 0].argsort()] for a in rows]
    tests = [np.arange(2, len(a)-1, 5) for a in rows]
    train = [np.delete(a, idx, axis=0) for a, idx in zip(rows, tests)]
    fits = joint(temps, train, beta=beta)
    errors = []
    for fit, a, idx in zip(fits, rows, tests):
        f, re, im = a[idx].T
        jw = 2j*np.pi*f
        curve = fit["curve"]
        tau = np.array(curve["tau_s"])
        mass = np.asarray(curve["gamma_ohm_per_ln_tau"])*np.log(tau[1]/tau[0])
        pred = fit["Rs"]+jw*fit["L_H"]+(1/(1+np.outer(jw, tau)))@mass
        errors.extend(abs(pred/(re+1j*im)-1)**2)
    return float(100*np.sqrt(np.mean(errors)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    eis = args.folder/"EIS_LSCrMn-SDC-NC.rar"
    table = args.folder/"Arrhenius ASR files.rar"
    for path, sha in [(eis, "df47f712e974e7d4f8d26f93ab070cd4921f124ea76fb1bf68dc989788907182"),
                      (table, "7bfe6ac246ba4fae9bc1f5ef5a44ac7df9bfd56d1c8a54e3ac597c345f1369f4")]:
        if hashlib.sha256(path.read_bytes()).hexdigest() != sha:
            raise ValueError("Use the original Zenodo 7060116 archives")
    args.output.mkdir(exist_ok=True, parents=True)
    for gas, name in [("air", "air_"), ("hydrogen", "wetH2-")]:
        ref = np.loadtxt(member(table, f"Arrhenius_LSCrMn-SDC-NC_{gas}.txt"),
                         skiprows=2, usecols=(0, 6, 10))
        ref = ref[np.argsort(ref[:, 0])]
        temps = list(range(630, 751, 30))
        if not np.array_equal(ref[:, 0], temps) or not np.allclose(ref[:, 1]*.32, ref[:, 2]):
            raise ValueError("Reference temperatures or ASR scaling changed")
        full = [np.loadtxt(member(eis, f"EIS_LSCrM-SDC-NC_{name}{v}C.txt")) for v in temps]
        series = {v: a[a[:, 0] <= 1e5] for v, a in zip(temps, full)}
        result = analyze(series, .64, 2)
        result["label"] = "Air" if gas == "air" else "Wet H2"
        result["raw_counts"] = list(map(len, full))
        fits = result["fits"]
        fits["source"] = dict(ASR=ref[:, 2].tolist(), **arrhenius(temps, ref[:, 2]))
        for key, item in fits.items():
            item["mape_pct"] = float(100*np.mean(abs(item["ASR"]/ref[:, 2]-1)))
            print(gas, key, round(item["Ea_eV"], 4), round(item["mape_pct"], 3))
        result["heldout_rms_pct"] = {str(b): heldout(temps, list(series.values()), b)
                                     for b in (0, .001, .01)}
        print(result["heldout_rms_pct"])
        checks = {}
        for cap, extra, penalty in [(1e5, 0, .001), (1e5, 2, .001), (1e5, 1, .01), (1e4, 1, .001)]:
            rows = [a[a[:, 0] <= cap] for a in full]
            drt = joint(temps, rows, beta=penalty, extension=extra)
            checks[f"Hz={cap},extension={extra},beta={penalty}"] = arrhenius(
                temps, [r["Rp"]*.32 for r in drt])["Ea_eV"]
        checks["ecm_10kHz"] = arrhenius(temps, [fit_ecm(a)["Rp"]*.32 for a in rows])["Ea_eV"]
        result["sensitivity_eV"] = checks
        print(checks, flush=True)
        (args.output/f"{gas}.json").write_text(json.dumps(result, allow_nan=False), encoding="utf8")


if __name__ == "__main__":
    main()
