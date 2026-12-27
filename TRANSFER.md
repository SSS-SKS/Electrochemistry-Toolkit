# 跨温度预测能改善多少？

![PrOx temperature transfer](transfer.png)

实验来自 [Bartłomiej Lemieszek, Gdańsk University of Technology (2025)](https://doi.org/10.34808/a7qc-sx44)。图和汇总结果为重新建模所得，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 发布。200 nm PrOx 对称氧电极，沿用[原始面积归一化口径](GLOBAL.md)。温度为 400、450、500 °C，各有 1%、3%、5%、10%、21% 氧浓度。保留不高于 50 kHz 的 626 个实验点。该基准只检验电极阻抗。

## 整档温度留出

| 平均复阻抗相对误差 | 400 °C 外推 | 450 °C 内插 | 500 °C 外推 | 全部 15 条谱 |
|---|---:|---:|---:|---:|
| Baseline | 10.25% | 5.08% | 9.15% | 8.16% |
| Physics | 7.45% | 3.46% | 3.26% | 4.72% |
| Joint | 7.70% | 3.53% | 3.27% | 4.84% |

每次用两个温度的 10 条谱训练。预测仅接收目标温度、氧浓度与频率。每条谱计算 100 × ‖预测 − 实测‖₂ / ‖实测‖₂，随后等权平均。All 行单独回拟全部谱，不参与预测。将 400 °C 实测复阻抗乘 1.3 后重跑，其留出折的 246 点预测、训练峰与拟合参数均保持不变。

图 b 将每条曲线分别减去自身最高频点实部后计算同一误差，三组依次为 9.93%、9.98%、10.11%。图 c 仅取虚部，依次为 16.45%、16.53%、16.55%。改善主要来自串联截距。DRT 在 450 °C 将弧形误差从 7.34% 降至 6.82%，在 400 °C 则从 12.40% 增至 13.39%。建议以 Physics 做本组绝对阻抗预测，保留 Joint 检查峰约束的影响。该比较经过同一数据集上的探索，尚需独立电极验证。

## 模型与假设

- Baseline 等权平均[原全局模型](DIFFUSION.md)的 RQ、Gerischer、有限透射 Warburg 三种快支路，慢支路均为 RQ。排除直流发散的阻挡边界。
- Physics 先全局拟合两支路，约束电阻与特征时间的活化能非负，逐谱投影非负 Rs 和 L。再用训练集拟合 Rs = B + (T/Tref) exp(a + E x)，x = (1/T − 1/Tref)/kB，T 用 K，E ≥ 0。对扣除 B 和温度因子后的电阻取对数回归。假设串联传输与氧浓度无关，电感取训练均值。两档温度无法识别独立背景 B，故取训练谱最高频实部最小值的 0%、10%、20% 三个情景。它们是敏感性假设。仅对 Joint 的三个电路分别平均误差，三档背景对应约 7.94%、4.98%、3.26%，不据此反选单一背景。
- Joint 在 Physics 的加权复残差后追加慢支路 ln R 与 ln τ 相对训练谱最大面积 DRT 峰的对数差，残差乘 0.1。DRT 使用 λ = 0.1、非负分布及电感项。有警告时权重减半，无峰则跳过。该软约束来自同一组数据，不提供独立观测。快慢仅按参考条件排序。留出 450 °C 时 RQ 快支路时间活化能触边，见 bounds 列。
- Physics 和 Joint 各自平均 3 × 3 个复预测，再评分。图 d–f 为 5% 氧浓度下 Joint 的实部最小至最大值。400、450、500 °C 各自全部氧浓度的实部落入范围的点数为 0/246、0/214、166/166。模型可能共同偏离实验，范围不能解释为置信区间。
- 每个频点将九个复预测相对均值的均方距离拆为电路、背景和交互三项。前两项为各因子分组均值相对总均值的均方距离，交互取余项。逐温度汇总后，背景项分别占总离散的 99.27%、99.70%、99.97%。这只描述所选情景之间的分歧。

## 复现

下载[公开 ZIP](https://mostwiedzy.pl/en/open-research-data/eis-measurements-at-different-po2-for-prox-oxygen-electrode-symmetrical-measurements,807011726826336-0) 并命名为 PrOx.zip。程序校验 SHA-256。最后一行需要装有 Origin 和 originpro 的 Windows 环境，使用新文件名。

```sh
python -m pip install -r requirements-drt.txt matplotlib
python transfer.py PrOx.zip transfer.json --prox
python plot_transfer.py transfer.json transfer.png
python plot_transfer.py transfer.json Temperature.opju
```

自有数据可省略 --prox 并传入 [CSV 清单](GLOBAL.md)。分析要求至少三个温度，每个训练折需覆盖多个氧浓度并能独立估计温度和氧浓度效应。绘图模板专用于上述 PrOx 网格。Origin 的 Points 表保留逐频预测与方差分量，Targets 表保留 DRT 约束，Fit 表按电路分组。图线与工作表关联，保存后重新打开并逐列校验。
