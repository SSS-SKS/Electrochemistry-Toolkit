# SPDX-License-Identifier: MIT
"""Native Origin graphs and worksheet readback for a global grid report."""
import argparse
import json
import math
from pathlib import Path


def export(data, out):
    import originpro as op

    if out.suffix.lower() != ".opju" or out.exists() or list(out.parent.glob(out.stem+"-*.png")):
        raise ValueError("Choose a new project name")
    colors = ["#194F83", "#138E94", "#CB582F", "#845594", "#82913A"]
    books, graphs = {}, {}

    def book(name, cols):
        w = op.new_book("w", template=str(root/"CREATE.otw"))[0]
        w.get_book().name = name
        w.cols = len(cols)
        for i, (label, values) in enumerate(cols.items()):
            w.from_list(i, list(values), lname=label, axis="X" if i == 0 else "Y")
        books[name] = cols
        return w

    def table(name, rows):
        if rows:
            return book(name, {key: [row[key] for row in rows] for key in rows[0]})

    def graph(name, series, xlabel, ylabel, corner):
        if not series:
            return
        page = op.new_graph(template=str(root/"line.otp"))
        page.name = name
        g = page[0]
        labels = []
        for j, (w, x, y, fx, fy, label) in enumerate(series):
            color = colors[j % len(colors)]
            q = g.add_plot(w, y, x, type="s")
            q.color = color
            q.symbol_size = 6
            curve = g.add_plot(w, fy, fx, type="l")
            curve.color = color
            curve.set_cmd("-w 1000")
            labels.append(rf"\l({2*j+2}) {label}")
        g.rescale()
        g.axis("x").title = xlabel
        g.axis("y").title = ylabel
        g.lt_exec("layer.x.thickness=3;layer.y.thickness=3;layer.x.showAxes=3;layer.y.showAxes=3;"
                  "layer.x2.thickness=3;layer.y2.thickness=3;"
                  "layer.x.label.font=font(Times New Roman);layer.y.label.font=font(Times New Roman);"
                  "xb.font=font(Times New Roman);yl.font=font(Times New Roman);legend -r;")
        g.label("Legend").text = "\n".join(labels)
        x, y = corner
        if name.startswith("Z"):
            lo, hi, _ = g.axis("x").limits
            g.set_xlim(lo, hi+.4*(hi-lo))
        g.lt_exec("legend.font=font(Times New Roman);legend.fsize=14;"
                  f"legend.x=layer.x.from+{x}*(layer.x.to-layer.x.from);"
                  f"legend.y=layer.y.from+{y}*(layer.y.to-layer.y.from);")
        graphs[name] = 2*len(labels)

    try:
        op.set_show(False)
        op.new(asksave=False)
        root = Path(op.path("e"))
        pars = data["params"]
        table("Shared", [dict(**r, **({"cut10k": data["fit_10kHz"][i]} if "fit_10kHz" in data else {}))
                         for i, r in enumerate(pars)])
        book("Corr", {"Parameter": [r["name"] for r in pars],
                      **{r["name"]: c for r, c in zip(pars, data["correlations"])}})
        book("Singular", {"Index": list(range(1, len(pars)+1)), "Value": data["singular_values"]})
        table("Diagnostics", [dict(draws=data["draws"], valid=data["valid"], seed=data["seed"],
                                    rank=data["rank"], refC=data["reference"][0], refFraction=data["reference"][1],
                                    RMS=data["rms_span_pct"], test1=data["holdout_pct"][0],
                                    test2=data["holdout_pct"][1])])
        rows, plots = [], {}
        for i, (r, a) in enumerate(zip(data["conditions"], data["measured"]), 1):
            row = dict(temp_C=r["temp"], fraction=r["p"], RMS_pct=r["rms_span_pct"],
                       overlap=int(r["overlap"]))
            for key, v in [("Rs", r["Rs"]), ("L", r["L"])]+[
                    (k+str(j), b[k]) for j, b in enumerate(r["branches"], 1) for k in ("R", "tau", "Q")]:
                for suffix, value in zip(["", "_lo", "_hi"], v):
                    row[key+suffix] = value
            rows.append(row)
            w = book(f"Spec{i}", {"Hz": [v[0] for v in a], "Re": [v[1] for v in a],
                                    "-Im": [-v[2] for v in a], "fit Re": r["real"],
                                    "fit -Im": [-v for v in r["imag"]]})
            plots.setdefault(r["temp"], []).append((w, 1, 2, 3, 4, f"{100*r['p']:g}%"))
        table("Conditions", rows)
        table("Damping", [dict(lam=float(key), temp_C=g["temp"], track=r["id"], m=r["m"],
                               half95=r["half95"], dominant=int(r["id"] == g["dominant"]))
                          for key, groups in data["sensitivity"].items() for g in groups
                          for r in g["tracks"] if "m" in r])
        for i, (temp, series) in enumerate(plots.items(), 1):
            graph(f"Z{i}", series, r"Z' (\g(W) cm\+(2))", r"-Z'' (\g(W) cm\+(2))", (.84, .75))
        lines, slopes, points = [], [], []
        for j, group in enumerate(data["orders"], 1):
            temp = group["temp"]
            for track in group["tracks"]:
                for p, r, tau in zip(track["p"], track["R"], track["tau"]):
                    points.append(dict(temp_C=temp, ID=track["id"], fraction=p, R=r, tau_s=tau))
                if "m" not in track:
                    continue
                main = track["id"] == group["dominant"]
                slopes.append(dict(temp_C=temp, ID=track["id"], n=len(track["p"]), main=int(main),
                                   m=track["m"], half95=track["half95"], R2=track["r2"]))
                if main:
                    w = book(f"Main{j}", {"log fraction": list(map(math.log10, track["p"])),
                                          "log R": list(map(math.log10, track["R"])),
                                          "log fit": list(map(math.log10, track["fitted"]))})
                    lines.append((w, 0, 1, 0, 2, f"{temp:g} °C"))
        table("Peaks", points)
        table("Orders", slopes)
        graph("Reaction", lines, r"log\-(10)(oxygen fraction)",
              r"log\-(10)(R\-(peak) / \g(W) cm\+(2))", (.83, .83))
        if "fit_10kHz" in data:
            page = op.new_graph(template=str(root/"line.otp"))
            page.name = "Intervals"
            g = page[0]
            for j, k in enumerate([2, 9, 5, 12]):
                r = pars[k]
                w = book(f"Band{j+1}", {"Index": [j+1, j+1],
                         "CI": [r["low"], r["high"]], "Point": [r["estimate"],r["estimate"]],
                         "Test": [data["fit_10kHz"][k]]*2})
                line = g.add_plot(w, 1, 0, type="l")
                line.color = colors[j % 2]
                line.set_cmd("-w 1650")
                pt = g.add_plot(w, 2, 0, type="s")
                pt.color = colors[j % 2]
                pt.symbol_size = 12
                cut = g.add_plot(w, 3, 0, type="s")
                cut.color = "#111111"
                cut.symbol_size = 7
            g.rescale()
            g.set_xlim(.5, 4.5, 1)
            g.set_ylim(-.4, 1.45, .2)
            g.axis("x").title = "1  Fast m       2  Slow m       3  Fast q       4  Slow q"
            g.axis("y").title = "Oxygen exponent"
            g.lt_exec("layer.x.thickness=3;layer.y.thickness=3;layer.x.showAxes=3;layer.y.showAxes=3;"
                      "layer.x2.thickness=3;layer.y2.thickness=3;layer.x.minorTicks=0;"
                      "layer.x.label.font=font(Times New Roman);layer.y.label.font=font(Times New Roman);"
                      "xb.font=font(Times New Roman);xb.fsize=15;yl.font=font(Times New Roman);legend -r;")
            g.label("Legend").text = r"\l(1) 95% CI   \l(2) 50 kHz   \l(3) 10 kHz"
            g.lt_exec("legend.font=font(Times New Roman);legend.fsize=14;legend.x=2.5;legend.y=1.28;")
            graphs["Intervals"] = 12
        if data.get("source"):
            table("Source", [data["source"]])
        if not op.save(str(out)):
            raise RuntimeError("Save failed")
        op.new(asksave=False)
        if not op.open(str(out), asksave=False):
            raise RuntimeError("Reopen failed")
        for name, cols in books.items():
            w = op.find_book("w", name)[0]
            for j, values in enumerate(cols.values()):
                check = w.to_list(j)
                if len(check) != len(values) or any((a != b if isinstance(b, str) else
                        not math.isclose(a, b, abs_tol=1e-12)) for a, b in zip(values, check)):
                    raise ValueError(f"Mismatch in {name}, column {j}")
        for name, count in graphs.items():
            page = op.find_graph(name)
            if len(page[0].plot_list()) != count:
                raise ValueError(f"Plot mismatch in {name}")
            page.activate()
            page.save_fig(str(out.with_name(out.stem+"-"+name+".png")), width=1800, replace=False)
        print("Verified", len(books), "worksheets and", len(graphs), "graphs")
    finally:
        op.exit()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    export(json.loads(args.report.read_text(encoding="utf-8-sig")), args.output.resolve())
