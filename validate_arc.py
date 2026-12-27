# SPDX-License-Identifier: MIT
"""Run two independent public SOFC benchmarks with a common inference protocol."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from bayes_arc import validate
from validate_prox import read
from validate_sofc import member

HASHES = {
    "LSCrMn-SDC-NC": "df47f712e974e7d4f8d26f93ab070cd4921f124ea76fb1bf68dc989788907182",
    "LSCrMn-SDC-BL": "2996ef6fffb4435de5bab15bf1ccd6ccaea5fc92e629cdb74262c274d47ca818",
    "LSCrMn": "b100e0dc853164f6c1ce33ea851d00a838eb43b36b8b044aeb25bba4820f5aa2",
    "SDC": "aa3c22b4bd9a2b463f6b08cc9ab4e6f4f498b7c7f287be567ac10232048bf939",
}


def grids(prox, folder):
    yield "PrOx", {k: a[a[:, 0] <= 50000] for k, a in read(prox).items()}
    for tag, sha in HASHES.items():
        path = folder/f"EIS_{tag}.rar"
        if hashlib.sha256(path.read_bytes()).hexdigest() != sha:
            raise ValueError("Expected Zenodo 7060116 original archives")
        for gas in ["air", "wetH2"]:
            grid = {}
            for t in range(630, 751, 30):
                temp = 631 if t == 630 and tag.endswith("BL") and gas == "air" else t
                sep = "_" if tag.endswith("NC") and gas == "air" else "-"
                name = tag.replace("LSCrMn-", "LSCrM-")
                a = np.loadtxt(member(path, f"EIS_{name}_{gas}{sep}{temp}C.txt"))
                # 1 is a constant design code, not a measured oxygen concentration.
                grid[temp, 1] = a[a[:, 0] <= 1e5]
            yield tag.split("-")[-1]+" "+gas, grid


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prox", type=Path)
    parser.add_argument("folder", type=Path)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    result = dict(scores=[], points=[], parameters=[])
    sensitivity = []
    for label, grid in grids(args.prox, args.folder):
        d = validate(grid, label)
        if label == "PrOx":
            from transfer import analyze
            previous = analyze(grid)["scores"]
            for row in d["scores"]:
                for name in ("Old", "Phys", "Joint"):
                    row[name] = next(s["shape"] for s in previous if s["model"] == name
                                     and s["temp"] == row["temp"] and s["fraction"] == row["group"])
            for noise in [.04, .08, .16]:
                scores = d["scores"] if noise == .08 else validate(grid, label, noise)["scores"]
                sensitivity.append(dict(noise=noise, **{k: np.mean([r[k] for r in scores])
                                        for k in ["double", "coverRe", "coverIm"]}))
        for key in result:
            result[key].extend(d[key])
        print(label, len(d["points"]), [round(float(np.mean([s[k] for s in d["scores"]])), 2)
                                        for k in ("single", "double", "coverRe", "coverIm")])
    result['sensitivity'] = sensitivity
    result["source"] = dict(PrOx="Lemieszek 10.34808/a7qc-sx44",
                            external="Sirvent et al. 10.5281/zenodo.7060116", license="CC BY 4.0")
    args.report.write_text(json.dumps(result, allow_nan=False), encoding="utf8")
