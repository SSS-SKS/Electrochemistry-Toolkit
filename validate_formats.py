# SPDX-License-Identifier: MIT
"""Offline validation of pinned impedance.py samples, without publishing raw exports."""
import hashlib
import math
from pathlib import Path
import argparse

from instruments import parse

SAMPLES = {
    "exampleDataGamry.DTA": ("037350b3237bbe241000ec382cc8ce86b36c95722bf5cec13968726a44ca0e97", 72),
    "exampleDataBioLogic.mpt": ("cfe550c6693ca5cf6472c5622b2ef200b8f7109ffa84606d018c47a88d227151", 43),
    "exampleDataGamryABORT.DTA": ("8c267dd1c0a31fa772b4314616f8e2d37c045345cc3ab8688f7d60470b7cba6c", 0),
    "exampleDataBioLogic_MissingFreq.mpt": ("f83527796fd3faa2da9c03be41d78784733083d36f9e4f711d718c5db1e439c1", 0),
}


def validate(folder):
    for file, (digest, n) in SAMPLES.items():
        path = folder/file
        raw = path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError(f"Expected unchanged sample {file}")
        try:
            rows = parse(path)
        except ValueError:
            if n:
                raise
            print(file, "rejected")
            continue
        if not n or len(rows) != n:
            raise ValueError(f"Unexpected row count for {file}")
        # Independent modulus and phase columns of the pinned fixtures.
        start = 6 if file.endswith(".DTA") else 3
        errors = []
        for line, (freq, re, im) in zip(raw.splitlines()[-n:], rows):
            cells = line.split()
            mag, phase = map(float, cells[start:start+2])
            if freq != float(cells[2 if start == 6 else 0]):
                raise ValueError("Frequency mismatch")
            errors.append((abs(math.hypot(re, im)/mag-1),
                           abs(math.degrees(math.atan2(im, re))-phase)))
        m, p = map(max, zip(*errors))
        if m > 1e-6 or p > 2e-5:
            raise ValueError("Magnitude or phase mismatch")
        print(file, n, m, p)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    validate(parser.parse_args().folder)
