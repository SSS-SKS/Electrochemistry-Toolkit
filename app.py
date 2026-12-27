# SPDX-License-Identifier: MIT
"""Loopback Streamlit viewer for a single signed EIS sweep."""
import csv
import io
import json
from pathlib import Path

import numpy as np
import plotly.graph_objects as go
import streamlit as st

from electrochem import HEADERS
from instruments import parse_bytes
from joint_rq import infer

st.set_page_config(page_title="Electrochemistry Toolkit", layout="wide")
navy, teal, rust, violet = "#204E80", "#008577", "#C3542F", "#7954A4"


def load(raw, name):
    if len(raw) > 2_000_000:
        raise ValueError("文件超过 2 MB")
    if name.lower().endswith(".csv"):
        reader = csv.reader(io.StringIO(raw.decode("utf-8-sig")), strict=True)
        if next(reader, None) != HEADERS["eis"]:
            raise ValueError("CSV 表头应为 f_Hz,Zreal_ohm,Zimag_ohm")
        try:
            return [list(map(float, row)) for row in reader if row]
        except ValueError:
            raise ValueError("CSV 数据区需要三列数值") from None
    return parse_bytes(raw)


def line(fig, x, y, label, color, dash="solid", markers=False):
    fig.add_trace(go.Scatter(x=x, y=y, name=label, mode="markers" if markers else "lines",
                             marker=dict(symbol="circle-open", size=7, color=color),
                             line=dict(color=color, width=2, dash=dash)))


def show(fig, x, y, log=False):
    fig.update_layout(height=375, template="plotly_white", font=dict(family="Times New Roman", size=15),
                      legend=dict(orientation="h", x=0, y=1.03, yanchor="bottom"),
                      margin=dict(l=25, r=20, t=65, b=30), xaxis_title=x, yaxis_title=y)
    fig.update_xaxes(type="log" if log else "linear", showline=True, mirror=True, ticks="inside")
    fig.update_yaxes(showline=True, mirror=True, ticks="inside")
    st.plotly_chart(fig, width="stretch", config={"displaylogo": False, "scrollZoom": False})


st.title("阻抗谱与弛豫过程")
st.caption("Electrochemistry Toolkit   /   DRT + ECM")
with st.sidebar:
    st.header("分析设置")
    source = st.radio("数据来源", ["公开 PrOx 示例", "本地单谱"])
    branches = st.segmented_control("RQ 支路数", [1, 2, 3], default=2, required=True)
    noise = st.slider("噪声标准差占实部跨度 (%)", .1, 5., 1., .1)
    reference = st.checkbox("叠加独立 DRT", True)
    st.caption("本地启动时，文件由本机 Streamlit 进程在内存中处理。共享服务器可读取上传内容，请勿在远程实例上传未发表数据。")
    st.markdown("[模型与复现说明](https://github.com/SSS-SKS/Electrochemistry-Toolkit/blob/main/JOINT.md)")

if source == "本地单谱":
    st.caption("CSV 使用 f_Hz,Zreal_ohm,Zimag_ohm，虚部保留原符号。也支持 Gamry DTA 和 BioLogic MPT 文本。")
    upload = st.file_uploader("选择一条阻抗谱", type=["csv", "dta", "mpt"])
    if upload is None:
        st.stop()
    unit = "Ω"
else:
    st.markdown("**PrOx · 450 °C · 5% 氧浓度**　 [Lemieszek, 2025](https://doi.org/10.34808/a7qc-sx44) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)")
    unit = "Ω cm²"

try:
    rows = (load(upload.getvalue(), upload.name) if source == "本地单谱" else
            json.loads(Path(__file__).with_name("prox_demo.json").read_text(encoding="utf8")))
    d = infer(rows, branches, noise/100)
except (ValueError, RuntimeError, csv.Error, np.linalg.LinAlgError) as exc:
    st.error(str(exc))
    st.stop()

a, b, c, e = st.columns(4)
a.metric("频率点", len(rows))
b.metric("复残差 RMS / 实部跨度", f"{d['rms_pct']:.3f}%")
c.metric("串联电阻中位数", f"{d['Rs'][1]:.4g} {unit}")
e.metric("频带内中心概率 ≥ 95%", f"{sum(r['in_band'] >= .95 for r in d['processes'])} / {branches}")

left, right = st.columns(2)
with left:
    st.subheader("Nyquist 图")
    g = go.Figure()
    line(g, d["re"], -np.array(d["im"]), "Data", navy, markers=True)
    line(g, d["fit_re"], -np.array(d["fit_im"]), "MAP", teal)
    g.update_yaxes(scaleanchor="x", scaleratio=1)
    show(g, f"Z′ ({unit})", f"−Z″ ({unit})")
with right:
    st.subheader("弛豫时间分布")
    g = go.Figure()
    t = d["times"]
    lo, mid, hi = d["total"]
    g.add_trace(go.Scatter(x=t+t[::-1], y=hi+lo[::-1], fill="toself", mode="lines",
                           line=dict(width=0), fillcolor="rgba(0,133,119,.14)",
                           hoverinfo="skip", name="95%"))
    line(g, t, mid, "Total", teal)
    for i, r in enumerate(d["processes"]):
        line(g, t, r["density"][1], f"P{i+1}", [rust, navy, violet][i], "dash")
    if reference:
        line(g, d["reference"]["tau_s"], d["reference"]["gamma_ohm_per_ln_tau"], "NNLS", "#777777", "dot")
    show(g, "τ (s)", f"γ per ln τ ({unit})", True)

for message in d["warnings"]:
    st.warning(message)
st.subheader("支路参数")
st.dataframe([{"支路": f"P{i+1}", f"R ({unit})": r["R"][1], "τ (ms)": 1000*r["tau"][1],
               "n": r["n"][1], "τ 95% 区间 (ms)": " – ".join(f"{v*1000:.4g}" for v in r["tau"][::2]),
               "中心在频带内": f"{r['in_band']:.1%}"} for i, r in enumerate(d["processes"])],
             hide_index=True, width="stretch")
st.caption("按 τ 由小到大排列。阴影为局部高斯近似下的逐点 95% 可信区间。支路数量由用户指定，不能仅凭峰位确认反应机制。")
with st.expander("检查频率残差"):
    g = go.Figure()
    for key, color in [("re", navy), ("im", rust)]:
        line(g, d["f"], np.array(d["fit_"+key])-d[key], key.upper(), color)
    show(g, "f (Hz)", f"Fit − data ({unit})", True)
d.update(unit=unit, source=source)
st.download_button("下载本次结果与输入数据", json.dumps(d, ensure_ascii=False, allow_nan=False),
                   "joint_rq.json", "application/json")
