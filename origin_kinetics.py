# SPDX-License-Identifier: MIT
"""Origin export of the paired SOFC benchmark and optional STF70 data."""
import argparse
import json
import math
from pathlib import Path


def export(folder, out, oxygen=False):
    import originpro as op

    if out.suffix.lower() != ".opju" or out.exists() or list(out.parent.glob(out.stem+"-*.png")):
        raise ValueError("Select a new .opju name")
    colors = ["#17578D", "#188876", "#C15C31", "#804988"]
    books, graphs = {}, {}

    def read(name):
        return json.loads((folder/(name+".json")).read_text(encoding="utf-8-sig"))

    def table(name, rows):
        w = op.new_book("w", template=str(root/"CREATE.otw"))[0]
        w.get_book().name = name
        w.cols = len(rows[0])
        books[name] = list(zip(*(r.values() for r in rows)))
        for i, (title, col) in enumerate(zip(rows[0], books[name])):
            w.from_list(i, list(col), lname=title, axis="X" if i == 0 else "Y")
        return w

    def graph(name, lines, xlabel, ylabel, pos):
        page = op.new_graph(template=str(root/"line.otp"))
        page.name = name
        g = page[0]
        labels = []
        for i, (w, x, y, fit, text) in enumerate(lines):
            p = g.add_plot(w, y, x, type="s" if fit is not None else "l")
            p.color = colors[i]
            if fit is not None:
                p.symbol_size = 8
                p = g.add_plot(w, fit, x, type="l")
                p.color = colors[i]
            p.set_cmd("-w 1050")
            labels.append(rf"\l({len(g.plot_list())}) {text}")
        g.rescale()
        if name.startswith("O"):
            lo, hi, _ = g.axis("y").limits
            g.set_ylim(lo, hi+.35*(hi-lo))
        if name.endswith("Test"):
            low, high, _ = g.axis("y").limits
            g.set_ylim(0, high*1.3)
        g.axis("x").title = xlabel
        g.axis("y").title = ylabel
        g.lt_exec("layer.x.thickness=3;layer.y.thickness=3;layer.x.showAxes=3;layer.y.showAxes=3;"
                  "layer.x2.thickness=3;layer.y2.thickness=3;"
                  "layer.x.label.font=font(Times New Roman);layer.y.label.font=font(Times New Roman);"
                  "xb.font=font(Times New Roman);yl.font=font(Times New Roman);legend -r;")
        g.label("Legend").text = "\n".join(labels)
        x, y = pos
        g.lt_exec("legend.font=font(Times New Roman);legend.fsize=14;"
                  f"legend.x=layer.x.from+{x}*(layer.x.to-layer.x.from);"
                  f"legend.y=layer.y.from+{y}*(layer.y.to-layer.y.from);")
        graphs[name] = sum(1 if line[3] is None else 2 for line in lines)

    try:
        op.set_show(False)
        op.new(asksave=False)
        root = Path(op.path("e"))
        energies, models, branches = [], [], []
        for tag, gas in [("Air", "air"), ("Wet", "hydrogen")]:
            d = read(gas)
            lines = []
            for method in ("independent", "joint"):
                for r in d[method]:
                    if "area" not in r:
                        continue
                    a, t = r["area"], r["time"]
                    name = tag+method[0].upper()+str(r["id"])
                    w = table(name, [dict(invT=x, logG=y, fit=z, temp_C=v, ASR=b, tau_s=q,
                                          logRate=h, rateFit=k)
                                     for x, y, z, v, b, q, h, k in zip(
                                         a["x"], a["y"], a["line"], r["temps"], r["ASR"],
                                         r["tau_s"], t["y"], t["line"])])
                    energies.append(dict(track=name, n=len(r["temps"]), area_eV=a["Ea_eV"],
                                         low=a["interval_eV"][0], high=a["interval_eV"][1],
                                         time_eV=t["Ea_eV"]))
                    if method == "independent":
                        lines.append((w, 0, 1, 2, f"P{r['id']}   {a['Ea_eV']:.3f} eV"))
            if lines:
                graph(tag+"Peaks", lines, r"1000 / T (K\+(-1))", "ln(T / ASR)", (.75, .84))
            for temp, report in zip(d["temps"], d["circuits"]):
                for r in report["candidates"]:
                    models.append(dict(temp_C=temp, gas=tag, RQ=r["order"], AICc=r["AICc"],
                                       BIC=r["BIC"], dAICc=r["delta_AICc"], dBIC=r["delta_BIC"],
                                       test_pct=r["holdout_pct"], Rs=r["Rs"], L_H=r["L_H"],
                                       Rp=r["Rp"], selected=int(report["selected"] == r["order"]),
                                       review=int(report["review"])))
                    for i, b in enumerate(r["branches"]):
                        branches.append(dict(temp_C=temp, gas=tag, RQ=r["order"], arc=i+1, **b))
            w = table(tag+"Errors", [dict(temp_C=v, **{"RQ"+str(r["order"]): r["holdout_pct"]
                                                      for r in c["candidates"]})
                                     for v, c in zip(d["temps"], d["circuits"])])
            graph(tag+"Test", [(w, 0, j, None, str(j)+" RQ") for j in (1, 2, 3)],
                  "Temperature (°C)", "Held-out RMS (%)", (.18, .885))
        table("Energies", energies)
        table("Models", models)
        table("Branches", branches)
        if oxygen:
            results = []
            for tag, d in read("oxygen").items():
                for key, fit in d["models"].items():
                    results.append(dict(series=tag, model=key, Ea_eV=fit["Ea_eV"], order=fit["order"],
                                        cvLogRMSE=fit["cv_log_rmse"], b0=fit["coefficients"][0],
                                        b1=fit["coefficients"][1], b2=fit["coefficients"][2],
                                        b3=fit["coefficients"][3] if key == "interaction" else 0))
                lines = []
                for i, (temp, _) in enumerate(d["orders"]):
                    rows = [dict(logFraction=math.log10(p), logASR=math.log10(r),
                                 logFit=math.log10(v), temp_C=c, fraction=p, ASR=r, fitted=v)
                            for (c,p,r), v in zip(d["rows"], d["models"]["interaction"]["predicted_ASR"])
                            if c == temp]
                    w = table("O"+tag+str(i), rows)
                    lines.append((w, 0, 1, 2, f"{temp:g} °C"))
                graph("O"+tag, lines, r"log\-(10)(oxygen fraction)",
                      r"log\-(10)(ASR / \g(W) cm\+(2))", (.82, .865))
            table("OxygenFits", results)
        credits = [dict(Author="Sirvent et al.", DOI="10.5281/zenodo.7060116", License="CC BY 4.0")]
        if oxygen:
            credits.extend(dict(Author="Aleksander Mroziński", DOI="10.34808/"+code,
                                License="CC BY-NC 4.0") for code in ["025x-zd88", "287t-yk82"])
        table("Sources", credits)
        if not op.save(str(out)):
            raise RuntimeError("Save failed")
        op.new(asksave=False)
        if not op.open(str(out), asksave=False):
            raise RuntimeError("Reopen failed")
        for name, cols in books.items():
            w = op.find_book("w", name)[0]
            for j, values in enumerate(cols):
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
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--oxygen", action="store_true")
    a = p.parse_args()
    export(a.folder, a.output.resolve(), a.oxygen)
