# SPDX-License-Identifier: MIT
"""Create an editable Origin contour from the uniformly spaced series grid."""
import argparse
import json
from pathlib import Path

import numpy as np


def matrix(data):
    x = np.log10(data["tau_s"])
    y = np.asarray(data["conditions"])
    z = np.asarray(data["gamma"], dtype=float)
    if z.shape != (len(y), len(x)) or not np.isfinite(z).all() or np.min(z) < 0:
        raise ValueError("Invalid gamma matrix")
    for axis in (x, y):
        diff = np.diff(axis)
        if len(axis) < 2 or not np.all(diff > 0) or not np.allclose(diff, diff[0], atol=0):
            raise ValueError("Origin matrix needs uniformly increasing coordinates")
    # Same guard as the peak integration. Never clip the retained interior values.
    return x[4:-4], y, z[:, 4:-4].copy()


def export(data, path, ylabel):
    import originpro as op

    x, y, z = matrix(data)
    if path.suffix.lower() != ".opju" or path.exists() or path.with_suffix(".png").exists():
        raise ValueError("Choose an unused .opju name")
    try:
        op.set_show(False)
        op.new(asksave=False)
        root = Path(op.path("e"))
        ms = op.new_book("m", template=str(root/"origin.otm"))[0]
        ms.get_book().name = "Density"
        ms.from_np(z)
        coords = [float(x[0]), float(x[-1]), float(y[0]), float(y[-1])]
        ms.xymap = coords
        page = op.new_graph(template=str(root/"contour.otp"))
        page.name = "DRTmap"
        gl = page[0]
        plot = gl.add_mplot(ms, z=0, type="contour")
        gl.rescale()
        levels = plot.zlevels
        levels["minors"] = 3
        if np.max(z) <= 0:
            raise ValueError("No interior density")
        unit = 10.**np.floor(np.log10(np.max(z)/8))/4
        step = np.ceil(np.max(z)/(8*unit))*unit
        levels["levels"] = (np.arange(9)*step).tolist()
        plot.zlevels = levels
        plot.colormap = "Viridis.pal"
        gl.axis("x").title = r"log\-(10)(\g(t) / s)"
        gl.axis("y").title = ylabel
        gl.lt_exec("layer.x.thickness=3;layer.y.thickness=3;layer.x.showAxes=3;"
                   "layer.y.showAxes=3;layer.x2.thickness=3;layer.y2.thickness=3;"
                   "layer.x.label.font=font(Times New Roman);layer.y.label.font=font(Times New Roman);"
                   "xb.font=font(Times New Roman);yl.font=font(Times New Roman);")
        gl.activate()
        gl.lt_exec(r'spectrum1.title$="\g(g) (\g(W))";spectrum1.font=font(Times New Roman);')
        gl.set_xlim(float(x[0]), float(x[-1]), 1)
        gl.set_ylim(float(y[0]), float(y[-1]))
        if not op.save(str(path)):
            raise RuntimeError("Save failed")
        op.new(asksave=False)
        if not op.open(str(path), asksave=False):
            raise RuntimeError("Reopen failed")
        ms = op.find_book("m", "Density")[0]
        page = op.find_graph("DRTmap")
        print(ms.xymap, ms.to_np2d().shape, len(page[0].plot_list()))
        if not np.allclose(ms.to_np2d(), z) or not np.allclose(ms.xymap, coords):
            raise RuntimeError("Readback mismatch")
        if len(page[0].plot_list()) != 1:
            raise RuntimeError("Expected one contour")
        page.activate()
        page.save_fig(str(path.with_suffix(".png")), width=2000, replace=False)
    finally:
        op.exit()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("series", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--ylabel", default="Condition")
    args = parser.parse_args()
    export(json.loads(args.series.read_text(encoding="utf-8-sig")), args.output.resolve(), args.ylabel)
