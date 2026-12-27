# 独立预测极化弧

![Held-out arc predictions and marginal prediction bands](arc.png)

上排为留出温度的实测谱与预测弧，横纵坐标等比例。下排为负虚部和近似逐点预测区间。三列分别取 PrOx 的 450 °C、5% 氧浓度，NC 空气及 LSCrMn 湿氢的 690 °C。三个示例均为内插。下表及逐谱输出包含外推。

## 公开实验与复现

- [Bartłomiej Lemieszek，Gdańsk University of Technology](https://doi.org/10.34808/a7qc-sx44) 发布的 [PrOx ZIP](https://mostwiedzy.pl/en/open-research-data/eis-measurements-at-different-po2-for-prox-oxygen-electrode-symmetrical-measurements,807011726826336-0)。15 条对称电极谱，≤50 kHz，共 626 点，沿用原表 Ω cm²。
- [Juan de Dios Sirvent 等，IREC](https://zenodo.org/records/7060116) 发布的 EIS_LSCrMn-SDC-NC.rar、EIS_LSCrMn-SDC-BL.rar、EIS_LSCrMn.rar、EIS_SDC.rar。纳米复合层、双层、LSCrMn、SDC 分别在空气与湿氢下测量，40 条谱，≤100 kHz，共 4880 点，保留 Ω。双层空气最低温按源文件名取 631 °C，其余组最低温为 630 °C。参见[配套论文](https://doi.org/10.1021/acsami.2c14044)。
- 两个来源的原始数据及本页重新计算的图表采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。代码采用 MIT 许可。

将 ZIP 命名为 PrOx.zip，四个 RAR 放在同一目录。校验器检查五个 SHA-256。使用能读 RAR 的 tar，例如 Windows 内置 bsdtar。最后一步需要 Windows、Origin 和 originpro，指定新文件名。

```sh
python -m pip install -r requirements-drt.txt matplotlib
python validate_arc.py PrOx.zip archives report.json
python plot_arc.py report.json arc.png
python plot_arc.py report.json SOFC.opju
```

自有单气氛数据可调用 `bayes_arc.validate({(temp_C, 1): matrix, ...}, label)`，matrix 每行是 Hz、实部、有符号虚部。1 是恒定的分组代码。多氧浓度数据用氧摩尔分数替换分组代码。要求至少三个温度，留出组的氧浓度必须在训练中出现。绘图模板对应公开基准。

## 跨温度结果

每次完整留出一个温度，包括该温度的所有氧浓度。只输入目标温度、已知组别与频率。PrOx 用于开发，IREC 采用相同模型设置，在每个材料与气氛组合内分别用剩余四温重新估计参数。外部检验衡量建模方法的可复用性，未测试跨材料直接套用参数。

| PrOx 极化弧相对误差 | 400 °C | 450 °C | 500 °C | 平均 |
|---|---:|---:|---:|---:|
| [原全局模型均值](TRANSFER.md) | 12.39% | 7.19% | 10.21% | 9.93% |
| 分组双 RQ | 9.46% | 3.64% | 6.84% | 6.65% |

相同贝叶斯双 RQ 关闭氧浓度分组修正时平均误差 9.55%。分组后相对原全局模型下降 33.0%。单 RQ 基准关闭分组修正。对于单气氛的外部组，双 RQ 也自动关闭分组修正。

| 外部组 | 单 RQ | 双 RQ |
|---|---:|---:|
| NC 空气 | 2.56% | 1.88% |
| NC 湿氢 | 3.63% | 3.14% |
| BL 空气 | 5.25% | 5.15% |
| BL 湿氢 | 3.86% | 3.75% |
| LSCrMn 空气 | 8.30% | 7.72% |
| LSCrMn 湿氢 | 3.20% | 2.93% |
| SDC 空气 | 2.94% | 2.98% |
| SDC 湿氢 | 4.52% | 4.45% |
| 平均 | 4.28% | 4.00% |

外部 40 条谱中 31 条改善。双 RQ 内插平均 2.55%，两端外推 6.17%。LSCrMn 空气 750 °C 外推误差为 14.08%。对于 SDC 空气，较简单的单 RQ 已具竞争力。

## 推断与误差定义

令 A(f) = Z(f) − Re Z(fmax)。预测曲线也独立做同一变换。这样消去恒定串联电阻，同时保留感性虚部和频带截断影响。该量不等于零频极化电阻。误差为 100 × ‖A预测 − A实测‖₂ / ‖A实测‖₂，逐谱等权平均。

每个训练折同时拟合共享电感和一至两个串联 RQ。每个支路阻抗为 R / [1 + (jωτ)ⁿ]。ln R 与 ln τ 均采用截距、逆温差除以玻尔兹曼常数、负对数氧浓度比的线性组合。参考温度和浓度为训练中位数。多浓度时第二支路的两个对数参数分别加零均值的浓度随机效应，标准差 0.14。支路按初值和先验区分，未强制时间排序。

经验贝叶斯先验以训练实部跨度与虚部峰时间的中位数确定尺度。双支路电阻中心取跨度的 0.2 和 0.8 倍，时间中心取峰时间的 0.02 和 1 倍。对数截距标准差 3。活化能先验均值 1.4 eV、标准差 0.8 eV，浓度指数为 0.35、0.5。n = 0.3 + 0.7 sigmoid(u)，u 的均值 1.5、标准差 1.4。ln L 以 ln(3×10⁻⁷) 为中心，标准差 2。各先验独立高斯。

复残差按每谱 √10 / (σ ‖A‖₂) 加权，以降低密集取样的影响。σ 默认 0.08。多起点求最大后验估计，使用包含先验的雅可比矩阵计算局部 Gauss–Newton 协方差 (JᵀJ)⁻¹。参数表为优化坐标，All 表示整组回拟。局部高斯近似只描述单个后验峰。

实虚部分别线性传播参数协方差，并加入标准差为 σ × 预测弧 RMS 的独立偏差项。图示为 ±1.96 倍合成标准差。实部最高频点因定义恒为零，覆盖统计剔除此点。名义 95% 逐点区间的实部和虚部覆盖率按谱平均，PrOx 为 99.09% 和 100%，外部为 99.82% 和 99.94%。区间偏宽。PrOx 改用 σ = 0.04 时覆盖为 93.21% 和 94.37%，误差 6.46%。该敏感性测试未用于调整外部验证设置。区间未计入模型选择、频率间相关性或跨实验室系统偏差。
