# SPDX-License-Identifier: MIT
"""Check mass accounting across public spectra and export cycle 121."""
import argparse
import json
from pathlib import Path
from statistics import median

from diagnostics import plot_drt, plot_kk, report
from validate_zenodo import spectra


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    records = []
    for cycle, rows in spectra(args.archive):
        pair = report(rows, inductance=True)
        d = pair["drt"]
        areas = d["areas"]
        assigned = sum(p["R_ohm"] for p in areas["peaks"])
        total = assigned + areas["edge_R_ohm"] + areas["unassigned_interior_R_ohm"]
        error = abs(total-d["integrated_R_ohm"])
        if error > 1e-10:
            raise ValueError(f"Mass mismatch at cycle {cycle}")
        counts = [len(s["detected_tau_s"]) for s in d["sensitivity"]]
        records.append(dict(cycle=cycle, error_ohm=error, counts=counts,
                            edge_fraction=areas["edge_R_ohm"]/total))
        if cycle == 121:
            (args.output/"paired.json").write_text(json.dumps(pair, allow_nan=False), encoding="utf8")
            plot_drt(d, args.output/"windows.png")
            plot_kk(pair["kk"], args.output/"residuals.png")
    print(json.dumps(dict(max_error_ohm=max(r["error_ohm"] for r in records),
                          median_edge_fraction=median(r["edge_fraction"] for r in records),
                          changed=sum(len(set(r["counts"])) > 1 for r in records),
                          records=records), allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
