# SPDX-License-Identifier: MIT
"""Convert tab-delimited Gamry ZCURVE and BioLogic EC-Lab ASCII EIS exports."""
import argparse
import csv
import math
from pathlib import Path
import sys

from electrochem import HEADERS


def number(token):
    token = token.strip().replace("−", "-")
    value = float(token.replace(",", "."))
    if not math.isfinite(value):
        raise ValueError("Nonfinite reading")
    return value


def parse(path):
    return parse_bytes(path.read_bytes())


def parse_bytes(raw):
    try:
        text = raw.decode("utf-8-sig")
    except UnicodeDecodeError:
        text = raw.decode("latin1")
    lines = [[s.strip().lower().replace("−", "-") for s in line.strip().split("\t")]
             for line in text.splitlines()]
    if any(r[0] == "experimentaborted" and "t" in r for r in lines):
        raise ValueError("Aborted Gamry experiment")
    blocks = [i for i, r in enumerate(lines) if r[:2] == ["zcurve", "table"]]
    if blocks:
        if len(blocks) != 1 or blocks[0]+2 >= len(lines):
            raise ValueError("Expected one complete Gamry ZCURVE")
        pos = blocks[0]+1
        keys = ("freq", "zreal", "zimag")
        start = pos+2
        sign = 1
    else:
        hits = [i for i, r in enumerate(lines) if "freq/hz" in r and "re(z)/ohm" in r]
        if len(hits) != 1:
            raise ValueError("Missing or ambiguous EC-Lab frequency header or unsupported format")
        pos = hits[0]
        imag = [s for s in lines[pos] if s in ("-im(z)/ohm", "im(z)/ohm")]
        if len(imag) != 1:
            raise ValueError("Expected one signed imaginary column")
        sign = -1 if imag[0].startswith("-") else 1
        keys = ("freq/hz", "re(z)/ohm", imag[0])
        start = pos+1
    header = lines[pos]
    if any(header.count(k) != 1 for k in keys):
        raise ValueError("Missing or duplicate impedance columns")
    idx = [header.index(k) for k in keys]
    if blocks and [lines[pos+1][i:i+1] for i in idx] != [["hz"], ["ohm"], ["ohm"]]:
        raise ValueError("Expected Hz and ohm")
    rows, seen, cycles = [], set(), set()
    for n, row in enumerate(lines[start:], start+1):
        if row == [""]:
            continue
        if blocks and row[1:2] == ["table"]:
            break
        try:
            f, re, im = [number(row[i]) for i in idx]
            if "cycle number" in header:
                cycles.add(number(row[header.index("cycle number")]))
        except (IndexError, ValueError) as exc:
            raise ValueError(f"Invalid impedance data on line {n}") from exc
        if f <= 0 or f in seen or len(cycles) > 1:
            raise ValueError(f"Require one sweep with distinct positive frequencies (line {n})")
        seen.add(f)
        rows.append((f, re, sign*im))
    if not rows:
        raise ValueError("No measurements")
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    args = parser.parse_args()
    try:
        data = parse(args.file)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADERS["eis"])
    writer.writerows(data)
