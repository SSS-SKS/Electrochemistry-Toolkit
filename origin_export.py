# SPDX-License-Identifier: MIT
"""Build native worksheet-linked graphs with an external Windows Origin session."""
import argparse
import json
import math
from pathlib import Path


def export(data, out):
    import originpro as op

    if any(out.with_name(out.stem+"-"+name+".png").exists()
           for name in ("LinKK", "Sensitivity", "PeakAreas")):
        raise ValueError("Preview already exists, choose a new project name")
    if out.suffix.lower() != ".opju" or out.exists():
        raise ValueError("Choose a new .opju file")
    kk, d = data["kk"]["reconstruction"], data["drt"]
    scans = d["sensitivity"]
    peaks = d["areas"]["peaks"]
    colors = ["#B9512C", "#D99E42", "#15558A", "#389184", "#685296"]
    tables = {}

    def book(name, cols):
        w = op.new_book("w", template=str(root/"CREATE.otw"))[0]
        w.get_book().name = name
        w.cols = len(cols)
        for j, (title, values) in enumerate(cols.items()):
            w.from_list(j, values, lname=title, axis="X" if j == 0 else "Y")
        tables[name] = cols
        return w

    def graph(name):
        page = op.new_graph(template=str(root/"line.otp"))
        page.name = name
        return page

    def format_layer(g, xlabel, ylabel):
        g.rescale()
        g.axis("x").title = xlabel
        g.axis("y").title = ylabel
        g.lt_exec("layer.x.thickness=3;layer.y.thickness=3;layer.x.showAxes=3;"
                  "layer.y.showAxes=3;layer.x2.thickness=3;layer.y2.thickness=3;"
                  "layer.x.label.font=font(Times New Roman);layer.y.label.font=font(Times New Roman);"
                  "xb.font=font(Times New Roman);yl.font=font(Times New Roman);")

    try:
        op.set_show(False)
        op.new(asksave=False)
        root = Path(op.path("e"))
        order = sorted(range(len(kk["f_Hz"])), key=kk["f_Hz"].__getitem__)
        freq = [kk["f_Hz"][i] for i in order]
        w = book("Residuals", {"log10(f / Hz)": list(map(math.log10, freq)),
                               "Real (%)": [kk["residual_real_pct"][i] for i in order],
                               "Imag (%)": [kk["residual_imag_pct"][i] for i in order],
                               "Zero": [0.]*len(freq), "Frequency (Hz)": freq})
        page = graph("LinKK")
        for j, g in enumerate([page[0], page.add_layer()]):
            g.activate()
            g.lt_exec("label -r legend;layer.unit=1;layer.left=17;layer.width=76;"
                      f"layer.top={6+48*j};layer.height=32;")
            z = g.add_plot(w, 3, 0, type="l")
            z.color = "#808080"
            z.set_cmd("-d 1", "-w 400")
            p = g.add_plot(w, j+1, 0, type="l")
            p.color = colors[2 if j == 0 else 0]
            p.set_cmd("-w 900")
            format_layer(g, "log10(f / Hz)" if j else " ", ("Real" if not j else "Imag") + " residual (%)")
            low, high, _ = g.axis("y").limits
            unit = 10**math.floor(math.log10((high-low)/4))
            step = next(t*unit for t in (1, 2, 5, 10) if t*unit >= (high-low)/5)
            g.set_ylim(step=step)
            g.lt_exec("label -r legend;layer.y.minorTicks=1;")
        tau = d["distribution"]["tau_s"]
        curves = {"log10(tau / s)": list(map(math.log10, tau[4:-4]))}
        curves.update({f"lambda {s['lam']:.0e}": s["density"][4:-4] for s in scans})
        w = book("Interior", curves)
        g = graph("Sensitivity")[0]
        for j, color in enumerate(colors):
            p = g.add_plot(w, j+1, 0, type="l")
            p.color = color
            p.set_cmd("-w 1350" if j == 2 else "-w 750")
        format_layer(g, r"log10(\g(t) / s)", r"\g(g) (\g(W))")
        g.set_xlim(math.floor(min(curves["log10(tau / s)"])), math.ceil(max(curves["log10(tau / s)"])), 1)
        g.set_ylim(0, 1.32*max(max(s["density"][4:-4]) for s in scans) or 1)
        g.lt_exec("legend -r;legend.font=font(Times New Roman);legend.fsize=15;legend.x=layer.x.to-0.16*(layer.x.to-layer.x.from);legend.y=0.80*layer.y.to;")
        book("FullDRT", {"tau (s)": tau, "gamma (Ohm)": d["distribution"]["gamma_ohm_per_ln_tau"]})
        book("Scan", {k: [s[k] for s in scans] for k in
                      ("lam", "rmse_ohm", "integrated_R_ohm", "edge_R_ohm")})
        if peaks:
            columns = {k: [p[k] for p in peaks] for k in ("tau_s", "lower_s", "upper_s", "R_ohm")}
            columns.update({f"R {s['lam']:.0e}": s["fixed_R_ohm"] for s in scans})
            w = book("Areas", {"Window": list(range(1, len(peaks)+1)), **columns})
            g = graph("PeakAreas")[0]
            bars = g.add_plot(w, 4, 0, type=203)
            bars.color = colors[2]
            format_layer(g, "Window number", r"Resistance (\g(W))")
            g.set_xlim(0, len(peaks)+1, 1)
            g.set_ylim(0, 1.15*max(columns["R_ohm"]))
            g.lt_exec("label -r legend;")
        if not op.save(str(out)):
            raise RuntimeError("Origin save failed")
        op.new(asksave=False)
        if not op.open(str(out), asksave=False):
            raise RuntimeError("Origin reopen failed")
        for name, cols in tables.items():
            sheet = op.find_book("w", name)[0]
            for j, values in enumerate(cols.values()):
                check = sheet.to_list(j)
                if len(check) != len(values) or any(not math.isclose(a, b, abs_tol=1e-12)
                                                    for a, b in zip(values, check)):
                    raise ValueError(f"Readback mismatch in {name} column {j}")
        graphs = [("LinKK", [2, 2]), ("Sensitivity", [5])]
        if peaks:
            graphs.append(("PeakAreas", [1]))
        for name, counts in graphs:
            page = op.find_graph(name)
            if [len(g.plot_list()) for g in page] != counts:
                raise ValueError("Unexpected graph layers")
            page.activate()
            page.save_fig(str(out.with_name(out.stem+"-"+name+".png")), width=1800, replace=False)
        print("Verified native graphs and", len(tables), "worksheets")
    finally:
        op.exit()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    export(json.loads(args.report.read_text(encoding="utf-8-sig")), args.out.resolve())
