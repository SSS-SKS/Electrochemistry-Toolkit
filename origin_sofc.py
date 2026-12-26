# SPDX-License-Identifier: MIT
"""Native Origin workbook and linked EIS, DRT and Arrhenius graphs per series."""
import argparse
import json
import math
from pathlib import Path


def export(inputs, out):
    import originpro as op

    if out.exists() or out.suffix.lower() != ".opju" or list(out.parent.glob(out.stem+"-*.png")):
        raise ValueError("Choose a new project name")
    tables, graphs = {}, {}
    colors = ["#184D83", "#148888", "#729B45", "#CF8228", "#B23B42"]

    def book(name, cols):
        w = op.new_book("w", template=str(root/"CREATE.otw"))[0]
        w.get_book().name = name
        w.cols = len(cols)
        for j, (title, values) in enumerate(cols.items()):
            w.from_list(j, values, lname=title, axis="X" if j == 0 else "Y")
        tables[name] = cols
        return w

    def graph(name, plots, xlabel, ylabel, legend, corner):
        page = op.new_graph(template=str(root/"line.otp"))
        page.name = name
        g = page[0]
        for w, x, y, mode, color in plots:
            p = g.add_plot(w, y, x, type=mode)
            p.color = color
            if mode == "l":
                p.set_cmd("-w 1050")
            else:
                p.symbol_size = 5 if "EIS" in name else 14-2*y
        g.rescale()
        if "EIS" in name:
            g.set_xlim(0, max(max(a[1] for a in rows) for rows in data["measured"])*1.4)
        if "DRT" in name:
            g.set_xlim(math.floor(math.log10(tau[0])), math.ceil(math.log10(tau[-1])), 1)
            g.set_ylim(0, 1.15*max(max(r["curve"]["gamma_ohm_per_ln_tau"]) for r in drt))
        page.lname = series_label+" "+name
        g.axis("x").title = xlabel
        g.axis("y").title = ylabel
        g.lt_exec("layer.x.thickness=3;layer.y.thickness=3;layer.x.showAxes=3;layer.y.showAxes=3;"
                  "layer.x2.thickness=3;layer.y2.thickness=3;"
                  "layer.x.label.font=font(Times New Roman);layer.y.label.font=font(Times New Roman);"
                  "xb.font=font(Times New Roman);yl.font=font(Times New Roman);legend -r;")
        g.label("Legend").text = "\n".join([series_label.replace("H2", r"H\-(2)")]+legend)
        x, y = corner
        g.lt_exec("legend.font=font(Times New Roman);legend.fsize=15;"
                  f"legend.x=layer.x.from+{x}*(layer.x.to-layer.x.from);"
                  f"legend.y=layer.y.from+{y}*(layer.y.to-layer.y.from);")
        graphs[name] = len(plots)

    try:
        op.set_show(False)
        op.new(asksave=False)
        root = Path(op.path("e"))
        for index, data in enumerate(inputs, 1):
            tag = "S"+str(index)
            series_label = data.get("label", tag)
            temps, fits = data["temps"], data["fits"]
            ecm, drt = data["ecm"], data["joint"]
            params = {"Temp (C)": temps, "Rs (Ohm)": [e["Rs"] for e in ecm],
                      "L (H)": [e["L_H"] for e in ecm], "Bound hit": [int(e["bound_hit"]) for e in ecm],
                      "ECM RMS (%)": [e["rms_pct"] for e in ecm],
                      "Lin KK RMS (%)": data["kk_rms_pct"], "DRT RMS (%)": [r["rms_pct"] for r in drt],
                      "DRT outside (%)": [100*r["outside_R"]/r["Rp"] for r in drt]}
            for j in (0, 1):
                for k in ("R", "tau_s", "n", "Q"):
                    params[f"{k} {j+1}"] = [e["branches"][j][k] for e in ecm]
            book(tag+"Params", params)
            book(tag+"Energy", {"Method": list(fits),
                                 "Ea (eV)": [f["Ea_eV"] for f in fits.values()],
                                 "Ea (kJ/mol)": [f["kJ_mol"] for f in fits.values()],
                                 "Low 95% (eV)": [f["interval_eV"][0] for f in fits.values()],
                                 "High 95% (eV)": [f["interval_eV"][1] for f in fits.values()]})
            tau = drt[0]["curve"]["tau_s"]
            curves = {"log10(tau/s)": list(map(math.log10, tau))}
            eis, labels = [], []
            for j, (temp, a, e, r) in enumerate(zip(temps, data["measured"], ecm, drt)):
                color = colors[j % len(colors)]
                w = book(tag+f"Z{j+1}", {"Hz": [v[0] for v in a], "Re": [v[1] for v in a],
                                         "-Im": [-v[2] for v in a], "ECM Re": e["real"],
                                         "ECM -Im": [-v for v in e["imag"]], "DRT Re": r["real"],
                                         "DRT -Im": [-v for v in r["imag"]]})
                eis.extend([(w, 1, 2, "s", color), (w, 3, 4, "l", color)])
                curves[f"{temp:g} C"] = r["curve"]["gamma_ohm_per_ln_tau"]
                labels.append(rf"\l({2*j+1}) \l({2*j+2}) {temp:g} °C")
            graph(tag+"EIS", eis, r"Z' (\g(W))", r"-Z'' (\g(W))", labels, (.85, .77))
            w = book(tag+"Gamma", curves)
            graph(tag+"DRT", [(w, 0, i+1, "l", colors[i % len(colors)]) for i in range(len(temps))],
                  r"log\-(10)(\g(t) / s)", r"\g(g) (\g(W))",
                  [rf"\l({i+1}) {v:g} °C" for i, v in enumerate(temps)], (.19, .76))
            cols = {"1000/T": fits["joint"]["x"]}
            plots, keylines = [], []
            for j, key in enumerate(k for k in ("joint", "ecm", "source") if k in fits):
                item = fits[key]
                cols[key] = item["y"]
                cols[key+" line"] = item["line"]
                keylines.append(rf"\l({2*j+1}) {key}  {item['Ea_eV']:.3f} eV")
            for key in fits:
                cols[key+" ASR"] = fits[key]["ASR"]
            w = book(tag+"Thermal", cols)
            for j in range(len(keylines)):
                plots.extend([(w, 0, 2*j+1, "s", colors[j*2]), (w, 0, 2*j+2, "l", colors[j*2])])
            ylabel = "ln(T / ASR)" if fits["joint"]["power"] else "ln(1 / ASR)"
            graph(tag+"Arr", plots, r"1000 / T (K\+(-1))", ylabel, keylines, (.75, .80))
        if not op.save(str(out)):
            raise RuntimeError("Save failed")
        op.new(asksave=False)
        if not op.open(str(out), asksave=False):
            raise RuntimeError("Reopen failed")
        for name, cols in tables.items():
            sheet = op.find_book("w", name)[0]
            for j, values in enumerate(cols.values()):
                check = sheet.to_list(j)
                if len(check) != len(values) or any((a != b if isinstance(b, str) else not math.isclose(a, b, abs_tol=1e-12))
                                                    for a, b in zip(values, check)):
                    raise ValueError(f"Mismatch in {name}, column {j}")
        for name, count in graphs.items():
            page = op.find_graph(name)
            if len(page[0].plot_list()) != count:
                raise ValueError(f"Plot count mismatch in {name}")
            page.activate()
            page.save_fig(str(out.with_name(out.stem+"-"+name+".png")), width=1800, replace=False)
        print("Verified", len(tables), "worksheets and", len(graphs), "graphs")
    finally:
        op.exit()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("reports", nargs="+", type=Path)
    args = parser.parse_args()
    export([json.loads(p.read_text(encoding="utf-8-sig")) for p in args.reports], args.output.resolve())
