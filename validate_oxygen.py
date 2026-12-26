# SPDX-License-Identifier: MIT
"""Read original Gdansk STF70 RCPE1/2 workbooks without redistributing their data."""
import argparse
import hashlib
import json
from pathlib import Path

from kinetics import oxygen

SHA = ["3a768b9ef93099f024febcae70c46b0516fe18a362ed93bbfb16277e300b144b",
       "31b26ad48d9fe03f6e09550242020ad3c452b899623c3ccd1112e500b200b1d4"]


def read(path, index):
    from openpyxl import load_workbook
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA[index]:
        raise ValueError("Use the original RCPE1 and RCPE2 files in that order")
    book = load_workbook(path, read_only=True, data_only=True)
    try:
        sheet = list(book.active.values)
    finally:
        book.close()
    temps = [int(s.split()[1]) for s in sheet[2][1:5]]
    return {(v, row[0]/100): r for row in sheet[3:14]
            for v, r in zip(temps, row[1:5]) if isinstance(r, (float, int))}


def validate(first, second):
    a, b = read(first, 0), read(second, 1)
    common = a.keys() & b.keys()
    tables = {"RCPE1": a, "RCPE2": b, "sum": {k: a[k]+b[k] for k in common}}
    return {label: oxygen([[*k, d[k]] for k in sorted(d)]) for label, d in tables.items()}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("first", type=Path)
    p.add_argument("second", type=Path)
    args = p.parse_args()
    print(json.dumps(validate(args.first, args.second), allow_nan=False))
