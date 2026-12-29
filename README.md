<img src="assets/cover.svg" alt="Electrochemistry Toolkit" width="100%" />

# Electrochemistry Toolkit

[![Tests](https://github.com/SSS-SKS/Electrochemistry-Toolkit/actions/workflows/check.yml/badge.svg)](https://github.com/SSS-SKS/Electrochemistry-Toolkit/actions/workflows/check.yml) · [MIT](LICENSE) · [中文说明](#数据与方法)

[Interactive lab](https://sss-sks.github.io/SSS-SKS/eis/) · [Quick start](#quick-start) · [Validation](VALIDATION.md) · [Data formats](JOINT.md)

Screen Tafel windows, fit a single RC arc or recover a nonnegative distribution of relaxation times (DRT). Python 3.10+. The CLI runs locally and never uploads data. Lin-KK uses NumPy. DRT adds SciPy and contour plots use Matplotlib.

## Interactive DRT and circuit analysis

[Try the PrOx demo](https://sss-sks.github.io/SSS-SKS/eis/) · [Run Streamlit locally](JOINT.md)

Compare one to three RQ branches, inspect the time intervals and export the joint fit. The online demo only serves precomputed public results. Use the local app for CSV, Gamry DTA or BioLogic MPT files.

## Bayesian prediction of SOFC polarization arcs

[Global RQ inference, uncertainty and external validation](ARC.md) · 55 measured spectra from two research groups. Temperature-held-out arc error fell from 9.93% to 6.65% on PrOx. The same method averaged 4.00% on 40 external spectra with separate calibration per material and gas.

## Cross-temperature SOFC prediction

[Activated transport, DRT constraints and model spread](TRANSFER.md) · PrOx symmetric electrodes, 15 measured spectra. Holding out complete temperatures reduced mean complex error from 8.16% to 4.72% with the physical model. Arc shape error remained near 10%.

## Diffusion and prediction across conditions

[Gerischer and finite Warburg elements, profile likelihood and grouped validation](DIFFUSION.md)

![Diffusion and held-out predictions](diffusion.png)

PrOx symmetric oxygen electrode. Adapted from [Lemieszek (2025)](https://doi.org/10.34808/a7qc-sx44), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

## Global oxygen-electrode fits

[DRT peak orders, shared circuit parameters, bootstrap intervals and identifiability](GLOBAL.md)

![PrOx symmetric oxygen electrode, 15 conditions](prox.png)

Adapted from [Bartłomiej Lemieszek, 2025](https://doi.org/10.34808/a7qc-sx44), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

## SOFC temperature series

[Peak activation energies, AICc/BIC selection and temperature–oxygen regression](KINETICS.md)

![Peak kinetics and held-out validation](kinetics.png)

Peak-area regressions and held-out impedance errors from [Sirvent et al.](https://zenodo.org/records/7060116), adapted under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

[Joint DRT, two-RQ circuit fits, apparent activation energies and editable Origin graphs](SOFC.md)

![Air and wet hydrogen measurements at five temperatures](sofc.png)

Symmetric cells with LSCrMn–SDC nanocomposite functional layers. Figure derived from [Sirvent et al.](https://zenodo.org/records/7060116), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

## Tafel and impedance examples

![Synthetic window screening and DRT](analysis.svg)

[Validation and limitations](VALIDATION.md) · [自动选区](#自动筛选-tafel-窗口) · [DRT 反演](#drt-反演)

[Peak areas, smoothing sensitivity, Lin-KK residuals and native Origin export](DIAGNOSTICS.md)

![Public experimental DRT and integration windows](windows.png)

Cycle 121 of cell 25C01. Derived from [Zhang et al.](https://zenodo.org/records/3633835), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

## Multi-spectrum analysis

[Import Gamry and EC-Lab text, estimate bootstrap intervals, track peaks and create editable Origin contours](SERIES.md).

![Public battery data, uncertainty and peak trajectories](tracking.png)

State V measurements from [Zhang et al.](https://zenodo.org/records/3633835), adapted under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Tracks indicate proximity in relaxation time.

## Quick start

```sh
python synthetic.py
python electrochem.py tafel synthetic/tafel.csv --auto
python electrochem.py tafel synthetic/tafel.csv --window 1e-5 1e-2
python electrochem.py eis synthetic/eis.csv
python -m pip install -r requirements-drt.txt
python electrochem.py drt synthetic/eis.csv --lambda 0.0001 > fit.json
python electrochem.py drt synthetic/eis.csv --distribution-csv > distribution.csv
python -m unittest -v
python benchmark.py
```

Run from the repository root. The generator refuses to overwrite an existing CSV. [plot_analysis.py](plot_analysis.py) regenerates the figure from synthetic seed 100. [preview.py](preview.py) generates the [single-arc example](preview.svg). No private measurements are included.

| Synthetic example | Known input | Expected fit |
|---|---|---|
| Tafel, 31 points | η = 0.4 + 0.06 log₁₀(\|j\|) in V | 60 mV/dec |
| EIS, 61 points | Rs = 3 Ω, Rct = 40 Ω, C = 100 μF | Peak near 39.79 Hz |

## 数据与方法

[锌空气全电池实验排查与数据核算](ZINC-AIR.md) · 涂层附着、显色与浮膜、功率密度、续跑记录和往返能效。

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

## 自动筛选 Tafel 窗口

输入应来自单次连续扫描，电流同号且绝对值严格单调，支持逆序。请先分离往返扫描。程序保留原始相邻关系，拒绝零电流、重复幅值和跨支路数据。

```sh
python electrochem.py tafel synthetic/tafel.csv --auto --min-points 8 --min-decades 0.75 --min-r2 0.995 --max-rmse-mv 2 --max-drift 0.12
```

[筛选程序](screening.py) 枚举连续窗口，遇到相邻间距超过 0.30 dec 时分段。候选窗口需同时满足以上点数、跨度、R² 和 RMSE 条件。按点数平分后，两半斜率需与整体同号，斜率差除以整体斜率绝对值不得超过 12%。两端各取 0.40 dec 范围内的数据，至少取四点，各端局部斜率相对整体偏差也不得超过 12%。

优先选跨度最大、其次点数最多、再其次 RMSE 最小的窗口。JSON 返回上下界、两半斜率差、最大端部偏差及所用阈值。无合格窗口时以非零状态退出。请用 `--window` 对照检查。计算量最坏为点数的平方。

## DRT 反演

[drt.py](drt.py) 接受与 EIS 相同的 CSV。要求至少 12 个互异正频率，总跨度 2 至 15 dec。模型为非负串联电阻与非负离散 RC 分布。各频点等权，实部和虚部同时拟合。

```text
Zfit = Rs + Σ m_j / (1 + i 2π f τ_j)
minimize mean(|Zfit − Z|²) + λ ||D²m||²    with Rs ≥ 0, m ≥ 0
γ_j = m_j / Δlnτ
```

在测量频带对应的 1/(2πf) 范围内，按 ln τ 等距取网格中点，每个数量级约 20 个。D² 是相邻电阻质量的二阶差分，Rs 不受惩罚。默认 λ 为 0.0001，可用 0.001 和 0.01 比较峰位与峰宽。正则化参数依赖离散化和噪声水平。

- 默认输出 JSON，包含串联电阻、分布积分电阻、复数 RMSE、峰位、重构阻抗和逐点残差幅值。峰位只报告去除两端各四格后，突出度达到内部最大密度 5% 的峰。
- `--distribution-csv` 把时间常数与密度写到标准输出，诊断写到标准错误。密度按自然对数定义，积分时需乘 Δlnτ。
- 感性响应、频率缺口和边界堆积可能导致偏差。请先检查警告和重构误差。可另行运行 `kk` 检查一致性。峰位不能单独用来指认反应机制。

## Lin-KK and automatic DRT smoothing

```sh
python electrochem.py kk synthetic/eis.csv
python electrochem.py drt synthetic/eis.csv --lambda auto
```

Lin-KK reports signed residuals, the worst frequency and a model-order sweep. Automatic DRT smoothing compares nine weights by holding out complex frequency pairs. Use `--inductance` for a series L term in DRT. [Methods and experiment](STATE-V.md).

![Public cell 25C01, State V, cycle-resolved DRT](state-v.png)

Cell 25C01, State V. Orange marks values above 0.5 Ω. The right edge shows unresolved boundary mass. Derived from [Zhang et al., Zenodo](https://doi.org/10.5281/zenodo.3633835) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The figure shares that license. MIT applies to code.

## Reproducibility

Tests cover exact recovery, a perturbed spectrum, a cathodic branch, sign and range checks, malformed inputs and overwrite protection. Please use generated examples when filing issues. Do not attach lab exports or identifying sample labels.
