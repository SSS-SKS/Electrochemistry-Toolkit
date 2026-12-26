# Electrochemistry Toolkit

[![Tests](https://github.com/SSS-SKS/Electrochemistry-Toolkit/actions/workflows/check.yml/badge.svg)](https://github.com/SSS-SKS/Electrochemistry-Toolkit/actions/workflows/check.yml) · [MIT](LICENSE) · [中文说明](#数据与方法)

Fit a signed Tafel slope in an explicit current window or estimate a single RC time constant from complex impedance. Python 3.10+, standard library only. The CLI reads local CSV files and writes JSON to standard output.

![Synthetic Tafel and Nyquist examples](preview.svg)

## Quick start

```sh
python synthetic.py
python electrochem.py tafel synthetic/tafel.csv --window 1e-5 1e-2
python electrochem.py eis synthetic/eis.csv
python -m unittest -v
```

Run from the repository root. The generator refuses to overwrite an existing CSV. [preview.py](preview.py) regenerates the figure from the built-in functions. No experimental measurements are included.

| Synthetic example | Known input | Expected fit |
|---|---|---|
| Tafel, 31 points | η = 0.4 + 0.06 log₁₀(\|j\|) in V | 60 mV/dec |
| EIS, 61 points | Rs = 3 Ω, Rct = 40 Ω, C = 100 μF | Peak near 39.79 Hz |

## 数据与方法

使用 UTF-8 逗号分隔文件。按以下顺序提供列名和数值。自己的数据请保存在仓库外，运行时直接传入文件路径。

| 分析 | CSV 表头 | 输入约定 |
|---|---|---|
| Tafel | `j_A_cm2,eta_V` | 带符号电流密度 A/cm²、过电位 V |
| EIS | `f_Hz,Zreal_ohm,Zimag_ohm` | 正频率 Hz、阻抗实部及带符号虚部 Ω |

**Tafel 拟合**　先按电流密度绝对值筛选闭区间，再对过电位和 log₁₀(|j|) 做普通最小二乘回归。保留斜率正负号，返回点数、跨越的数量级、截距、R² 和均方根误差。窗口中需有至少三个不同的电流幅值，不能混合阴阳极支路。请先根据实验条件选择动力学区间，并自行处理参考电位和电阻补偿。高 R² 不能单独确证反应机理。

**阻抗拟合**　采用 Rs 与 Rct、C 的并联支路串联的模型。输入是 Im Z，绘制 Nyquist 图时才取负。每个复数点权重相同。

```text
Z(f) = Rs + Rct / (1 + i 2π f τ)
τ = Rct C
```

程序在测量频带对应的对数时间常数区间内粗扫，再细化最优区间。每个候选时间常数下求解两个线性电阻参数，结果包含复数残差的均方根。若频带未覆盖单弧峰值，或所得电阻不符合约束，程序会报错。该模型不包含扩散尾、常相位元件或多弧分解。

## Reproducibility

Tests cover exact recovery, a perturbed spectrum, a cathodic branch, sign and range checks, malformed inputs and overwrite protection. Please use generated examples when filing issues. Do not attach lab exports or identifying sample labels.
