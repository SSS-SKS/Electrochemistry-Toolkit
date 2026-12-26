# SPDX-License-Identifier: MIT
"""Public State V cycle and temperature comparisons with the verified Zenodo ZIP."""
import argparse
import io
import json
from pathlib import Path
import zipfile

import numpy as np

from series import analyze, bootstrap
from validate_zenodo import spectra


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    cycles = dict(spectra(args.archive))
    args.output.mkdir(parents=True, exist_ok=False)

    def save(name, result):
        (args.output/name).write_text(json.dumps(result, allow_nan=False), encoding="utf8")

    save("cycles.json", analyze(cycles, inductance=True))
    temps = {}
    with zipfile.ZipFile(args.archive) as z:
        for temp in (25, 35, 45):
            table = np.loadtxt(io.BytesIO(z.read(f"EIS data/EIS_state_V_{temp}C01.txt")), skiprows=1)
            rows = table[table[:, 1] == 121, 2:5].copy()
            rows[:, 2] *= -1
            temps[temp] = rows
    save("temperatures.json", analyze(temps, inductance=True))
    save("intervals.json", bootstrap(cycles[121], 1e-5, True))


if __name__ == "__main__":
    main()
