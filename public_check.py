# SPDX-License-Identifier: MIT
"""Optional out-of-sample check on the pinned impedance.py tutorial dataset."""
import hashlib
import io
import json
from pathlib import Path
import sys

import numpy as np
from drt import drt

SOURCE = ("https://raw.githubusercontent.com/ECSHackWeek/impedance.py/"
          "e175ad2b2ce66006423038480cc8ce4d899d7886/docs/source/_static/exampleData.csv")
SHA256 = "7a6185b5e95e7457dc38a1e6bdc98e6c3a986fe9973592095020bab070fd47d2"


def check(rows):
    full = drt(rows)
    train, test = rows[::2], rows[1::2]
    test = test[test[:, 0] < train[-1, 0]]  # no extrapolation
    fit = drt(train)
    tau = np.array(fit["distribution"]["tau_s"])
    gamma = np.array(fit["distribution"]["gamma_ohm_per_ln_tau"])
    mass = gamma*np.diff(np.log(tau)).mean()
    pred = fit["Rs_ohm"] + (mass/(1+2j*np.pi*test[:, 0, None]*tau)).sum(axis=1)
    truth = test[:, 1]+1j*test[:, 2]
    return dict(n=len(rows), full_warnings=full["warnings"], full_peaks_s=full["peak_tau_s"],
                train=len(train), test=len(test), held_out_relative_l2=float(
                    np.linalg.norm(pred-truth)/np.linalg.norm(truth)))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Supply the original CSV downloaded from " + SOURCE)
    raw = Path(sys.argv[1]).read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA256:
        raise SystemExit("Expected the unmodified tutorial CSV from " + SOURCE)
    points = np.loadtxt(io.BytesIO(raw), delimiter=",")
    print(json.dumps(dict(full=check(points), negative_imag=check(points[points[:, 2] < 0])), indent=2))
