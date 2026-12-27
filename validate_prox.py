# SPDX-License-Identifier: MIT
"""Read the original CC BY 4.0 PrOx symmetric electrode archive (10.34808/a7qc-sx44)."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import re
import zipfile

import numpy as np

SHA = "22f045135f82ac28bb76b867b8d0880303065e172512020c69f5c8713b3d1840"


def read(path):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA:
        raise ValueError("Expected original PrOx ZIP")
    data = {}
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        for name in z.namelist():
            match = re.search(r"pO2 - (\d+)%/PrOx_(\d+)°C_EIS_symmetrical_25mV.txt$", name)
            if not match:
                continue
            pct, temp = map(int, match.groups())
            a = np.loadtxt(io.BytesIO(z.read(name)), skiprows=11, delimiter=",")
            if np.any(a[:, 7] != 0):
                raise ValueError("Instrument error")
            data[temp, pct/100] = a[:, [0, 4, 5]]
    if set(data) != {(v, p/100) for v in (400, 450, 500) for p in (1, 3, 5, 10, 21)}:
        raise ValueError("Incomplete grid")
    return data


if __name__ == "__main__":
    from global_ecm import analyze_grid, GlobalRQ

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("report", type=Path)
    parser.add_argument("--draws", type=int, default=1000)
    args = parser.parse_args()
    data = read(args.archive)
    grid = {key: a[a[:, 0] <= 5e4] for key, a in data.items()}
    result = analyze_grid(grid, args.draws)
    result["source"] = {"Author": "Bart\u0142omiej Lemieszek", "DOI": "10.34808/a7qc-sx44", "License": "CC BY 4.0"}
    result["raw_total"] = sum(map(len, data.values()))
    m = GlobalRQ({key: a[a[:, 0] <= 1e4] for key, a in data.items()})
    result["fit_10kHz"] = m.solve(m.z).tolist()
    args.report.write_text(json.dumps(result, allow_nan=False), encoding="utf8")
    print(result["valid"], result["rank"], result["condition"], result["holdout_pct"])
