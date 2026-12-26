# 分峰动力学、电路选择与氧分压响应

![Peak area and circuit validation](kinetics.png)

图 a 采用 [Sirvent 等的 NC 对称电池数据](https://zenodo.org/records/7060116)，按空气、湿氢分别追踪。图 b、c 对比留出频点的误差。图根据原始测量重新计算，采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)，代码采用 MIT 许可。

## 分峰活化能

沿用 [SOFC 输入、频带和面积换算](SOFC.md)，按相邻温度匹配，门限为 0.35 decade。峰编号仅在各自气氛和反演方式内有效。逐谱对峰谷间的 γ 积分，再拟合 ln(T / ASR峰) 对 1000/T 的斜率。另以 ln(1/τ峰) 独立求时间尺度活化能。两种值的物理意义不同。程序拒绝有匹配歧义或不足三个温度的轨迹，在报告中保留原因。

| 独立反演 | 温度点数 | 面积法 / eV | 95% 回归区间 / eV | 时间尺度法 / eV |
|---|---:|---:|---:|---:|
| 空气 P1 | 5 | 1.644 | 1.594–1.694 | 1.271 |
| 湿氢 P1 | 5 | 1.092 | 0.888–1.296 | 0.908 |
| 湿氢 P2 | 5 | 1.295 | 1.244–1.346 | 1.013 |

独立反演使用前述联合模型的 β = 0 对照。β = 0.001 时，湿氢 P2 仍有五点，面积法为 1.290 eV。湿氢短时间常数峰的连续追踪中断，空气仅有一条三点轨迹满足条件。区间只反映直线回归残差，不含分峰、温度误差和低频外推的不确定性。

## AICc 和 BIC

候选电路共用 R₀ 和 L，串联一至三个 R∥CPE 支路。每种电路分别进行四初值拟合。令 N 为频点数的两倍，k = 3 + 3 × 支路数，包含一个残差方差参数。RSS 为用 |Z| 归一化后的复数残差模平方之和。按实部、虚部误差独立同方差的近似，省略各候选相同的常数。

```text
D    = N ln(RSS/N)
AICc = D + 2k + 2k(k+1)/(N-k-1)
BIC  = D + k ln(N)
```

以最小 BIC 为默认选择，报告两个准则的名次依据、差值和相对权重。准则不一致、次优 ΔBIC < 2、秩亏、参数触界、指数低于 0.31 或两个支路间距小于 0.35 decade 时标记 review。候选集合与误差假设会影响结论。

两种准则对 10 条谱均优选三支路。各模型另按升频序从第 3 个点起每隔 5 点留出一对实虚部，其余点重新拟合。三支路在十条谱中的留出误差均最低。空气三种模型的相对 RMS 中位数分别为 1.126%、0.743%、0.458%，湿氢为 1.556%、0.565%、0.398%。空气 690 °C 和湿氢 690–750 °C 需复核。电路支路数不能直接解释为独立反应数。

## 温度与氧分压

`kinetics.py oxygen` 接收带表头 `temp_C,oxygen_fraction,ASR_ohm_cm2` 的 CSV。在总压相同的前提下使用氧摩尔分数，如 21% 输入 0.21。保持样品、偏压、湿度和电极归一化一致。至少三个温度和三个氧浓度，重复点须先汇总。整温度留出时设计矩阵也需满秩。

```text
x = 1000/T - 1000/923.15
u = ln(oxygen_fraction / 0.21)
ln(T^p / ASR) = b0 + b1 x + b2 u + b3 x u
Ea(u) = -1000 kB (b1 + b3 u)
m(T) = b2 + b3 x
```

p 默认为 1，可选 0。m 是 ASR ∝ pO₂⁻ᵐ 的表观指数。加性模型令 b3 为零。分别留出每个温度的全部观测，比较对数尺度的预测 RMSE。交互项是否值得保留应结合该指标、残差和实验背景判断。指数无法单独确定反应机理。

独立验证使用 Aleksander Mroziński 公开的 STF70/CGO 对称电极 [R-CPE1](https://doi.org/10.34808/025x-zd88) 和 [R-CPE2](https://doi.org/10.34808/287t-yk82) 支路电阻，原数据受 [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) 许可约束。仅读取原表的数值单元格，支路相加仅限同时有值的条件。缺测不计零。此分析使用作者拟合表，不对其做原始谱分峰。两种材料独立处理。

## 复现

首先按 [SOFC 说明](SOFC.md) 生成 results/air.json 和 results/hydrogen.json。在单独的新目录中保存动力学输出，避免覆盖输入。Windows 请使用 UTF-8 输出。

```sh
mkdir derived
python kinetics.py spectra results/air.json > derived/air.json
python kinetics.py spectra results/hydrogen.json > derived/hydrogen.json
python plot_kinetics.py derived kinetics.png
python origin_kinetics.py derived NC.opju
```

对自有氧分压 CSV 可运行 `python kinetics.py oxygen oxygen.csv > response.json`。对上述 STF70 公开案例，按 R-CPE1、R-CPE2 顺序提供两个原始工作簿，校验脚本通过 SHA-256 确认文件身份。

```sh
python -m pip install openpyxl
python validate_oxygen.py Elchemea_fitting_values_STF70_T800_RCPE1_resistance.xlsx Elchemea_fitting_values_STF70_T800_RCPE2_resistance.xlsx > derived/oxygen.json
python plot_kinetics.py derived oxygen.png --oxygen
python origin_kinetics.py derived Kinetics.opju --oxygen
```

Origin 导出需 Windows、Origin 与外部 Python 的 originpro。工程中 Air、Wet 分别对应空气和湿氢，I、J 表示独立和联合反演。氧分压图展示交互模型，用 OxygenFits 核查两种模型的误差。工作表可编辑，重新反演需再运行 Python。请将实验报告、工程和仪器原始文件留在本地。
