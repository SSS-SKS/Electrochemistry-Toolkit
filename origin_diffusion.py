# SPDX-License-Identifier: MIT
"""Export and verify editable PrOx diffusion and prediction diagnostics."""
from contextlib import contextmanager
import argparse
import json
import math
from pathlib import Path


@contextmanager
def project(data, out):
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

    def graph(name, curves, xlabel, ylabel, limits=None, cutoff=False, ylim=None, symbols=False):
        page = op.new_graph(template=str(root/"line.otp"))
        page.name = name
        g = page[0]
        labels = []
        for j, (w, x, y, title) in enumerate(curves):
            q = g.add_plot(w, y, x, type="s" if (name == "Transfer" or symbols) and j == 0 else "l")
            q.color = ["#174b80", "#078178", "#c04a24", "#817590", "#555555"][j]
            if (name == "Transfer" or symbols) and j == 0:
                q.symbol_size = 8
            elif cutoff and j == len(curves)-1:
                q.color = "#777777"
                q.set_cmd("-d 1", "-w 500")
            else:
                q.set_cmd("-w 1100")
            labels.append(rf"\l({j+1}) {title}")
        g.rescale()
        if limits is not None:
            g.set_xlim(*limits)
        if ylim:
            g.set_ylim(*ylim)
        elif cutoff:
            g.set_ylim(0, 12, 2)
        else:
            g.set_ylim(0, g.axis("y").limits[1]*1.45)
        g.axis("x").title = xlabel
        g.axis("y").title = ylabel
        g.lt_exec("layer.x.thickness=3;layer.y.thickness=3;layer.x.showAxes=3;layer.y.showAxes=3;"
                  "layer.x2.thickness=3;layer.y2.thickness=3;"
                  "layer.x.label.font=font(Times New Roman);layer.y.label.font=font(Times New Roman);"
                  "xb.font=font(Times New Roman);yl.font=font(Times New Roman);legend -r;")
        g.label("Legend").text = "    ".join(labels)
        height = 1.07 if cutoff or ylim else .92
        g.lt_exec("legend.font=font(Times New Roman);legend.fsize=14;"
                  "legend.x=layer.x.from+0.5*(layer.x.to-layer.x.from);"
                  f"legend.y=layer.y.from+{height}*(layer.y.to-layer.y.from);")
        graphs[name] = len(curves)

    try:
        op.set_show(False)
        op.new(asksave=False)
        root = Path(op.path("e"))
        yield book, table, graph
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


def export(data, out):
    with project(data, out) as (book, table, graph):
        params, intervals, tests, local = [], [], [], []
        lines = {"fast_m": [], "slow_m": [], "fast_n": [], "cut": []}
        folds = {"temperature": [], "oxygen": []}
        for m in data["models"]:
            tag = m["kind"]
            for name, value in m["params"].items():
                params.append(dict(model=tag, parameter=name, estimate=value, cut10k=m["cut10k"][name],
                                   active=int(name in m["active"])))
            for r in m["fits"]:
                local.append(dict(model=tag, temp=r["temp"], fraction=r["fraction"], Rs=r["rs"], L=r["L"]))
            for r in m["profiles"]+([m["cut_profile"]] if "cut_profile" in m else []):
                cut = r is m.get("cut_profile")
                key = "cut" if cut else r["name"]
                title = "10 kHz" if cut else tag
                w = book(tag+key.replace("_", ""), {"Value": [v[0] for v in r["points"]],
                                                   "Deviance": [v[1] for v in r["points"]]})
                lines[key].append((w, 0, 1, title))
                for low, high in r["segments"]:
                    intervals.append(dict(model=tag, parameter=key, estimate=r["estimate"],
                                          low=low, high=high))
            for key, group in m["folds"].items():
                w = book(tag+key, {"Condition": [v["level"]*(100 if key == "oxygen" else 1) for v in group],
                                   "Error pct": [v["relative_pct"] for v in group],
                                   "Span pct": [v["span_pct"] for v in group]})
                folds[key].append((w, 0, 1, tag))
                for v in group:
                    for r in v["scores"]:
                        tests.append(dict(model=tag, axis=key, held_out=v["level"], temp_C=r["temp"],
                                          fraction=r["fraction"], relative_pct=r["relative_pct"],
                                          span_pct=r["span_pct"], rmse=r["rmse"],
                                          outside=int(v["extrapolation"])))
        point_rows = []
        for i, measured in enumerate(data["measured"]):
            first = data["models"][0]["fits"][i]
            tc, pressure = first["temp"], first["fraction"]
            cols = {}
            for m in data["models"]:
                tag = m["kind"]
                cols[tag+"Fit"] = m["fits"][i]
                for key, suffix in [("temperature", "Tout"), ("oxygen", "Pout")]:
                    cols[tag+suffix] = next(r for fold in m["folds"][key] for r in fold["scores"]
                                            if r["temp"] == tc and r["fraction"] == pressure)
            for j, (freq, re, im) in enumerate(measured):
                row = dict(temp_C=tc, fraction=pressure, Hz=freq, Re=re, Im=im)
                for label, series in cols.items():
                    row[label+" Re"] = series["real"][j]
                    row[label+" Im"] = series["imag"][j]
                point_rows.append(row)
        table("AllPoints", point_rows)
        table("Parameters", params)
        table("LocalFit", local)
        table("Intervals", intervals)
        table("TestScores", tests)
        table("Overview", [dict(model=m["kind"], span_pct=m["span_pct"], rank=m["rank"],
                                constraints=" / ".join(m["active"]) or "None") for m in data["models"]])
        baseline = lines["fast_m"][0]
        lines["cut"].insert(0, (*baseline[:3], "50 kHz"))
        for key, name, label, lim in [
                ("fast_m", "FastM", "Fast branch m", (-.18, .26, .05)),
                ("slow_m", "SlowM", "Slow branch m", (.50, .62, .02)),
                ("fast_n", "FastN", "Fast RQ exponent n", (.29, .55, .05)),
                ("cut", "Cutoff", "Fast RQ oxygen exponent m", (-.24, .34, .1))]:
            ref = book("Level"+name, {"X": lim[:2], "95 percent": [3.841459]*2})
            graph(name, lines[key]+[(ref, 0, 1, "95%")], label, "-2 Delta ln L", lim, True)
        graph("TempCV", folds["temperature"], "Held-out temperature (°C)", "Mean relative error (%)",
              (390, 510, 50))
        graph("OxygenCV", folds["oxygen"], "Held-out oxygen fraction (%)", "Mean relative error (%)")
        m = data["models"][1]
        i = next(i for i, r in enumerate(m["fits"]) if r["temp"] == 450 and r["fraction"] == .05)
        a = data["measured"][i]
        cols = {"Hz": [v[0] for v in a], "Re": [v[1] for v in a], "-Im": [-v[2] for v in a]}
        for key in ("temperature", "oxygen"):
            r = next(r for v in m["folds"][key] for r in v["scores"]
                     if r["temp"] == 450 and r["fraction"] == .05)
            cols[key+" Re"], cols[key+" -Im"] = r["real"], [-v for v in r["imag"]]
        w = book("Prediction", cols)
        graph("Transfer", [(w, 1, 2, "Measured"), (w, 3, 4, "450 °C out"), (w, 5, 6, "5% out")],
              r"Z' (\g(W) cm\+(2))", r"-Z'' (\g(W) cm\+(2))")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    export(json.loads(args.report.read_text(encoding="utf-8-sig")), args.output.resolve())
