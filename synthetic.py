# SPDX-License-Identifier: MIT
"""Generate exact synthetic curves. Refuse to overwrite existing files."""
import csv
import math
from pathlib import Path
from electrochem import HEADERS


def generate(directory):
    directory.mkdir(exist_ok=True)
    for kind in HEADERS:
        with (directory / (kind+".csv")).open("x", newline="", encoding="utf-8") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(HEADERS[kind])
            if kind == "tafel":
                for k in range(31):
                    j = 10**(-5+k/10)
                    writer.writerow([j, 0.4+0.06*math.log10(j)])
            else:
                for k in range(61):
                    hz = 10**(-1+k/10)
                    z = 3 + 40/(1+2j*math.pi*hz*40*0.0001)
                    writer.writerow([hz, z.real, z.imag])


if __name__ == "__main__":
    generate(Path("synthetic"))
