# 峰面积、正则化与 Lin-KK 残差

以下两图取自 [Zhang 等公开的电池实验](https://zenodo.org/records/3633835)，25C01 电芯、State V、第 121 圈。由原始负虚部还原阻抗后计算残差与 DRT。两图按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 发布。代码采用 MIT 许可。

![DRT and fixed-window sensitivity](windows.png)

左图仅展示去掉两端各四个网格后的内部区域。蓝线为四折交叉验证选中的 λ = 10⁻⁵。右图蓝柱为参考谱的窗口积分，红线为固定窗口在五档 λ 下的最小值至最大值，不表示统计置信区间。按时间常数从小到大排列，第五窗覆盖 3.99 至 19.99 ms，积分为 0.323 Ω，扫描范围为 0.313 至 0.349 Ω。五档分别检出 7、7、7、5、5 个内部峰。

![Lin-KK real and imaginary residuals](residuals.png)

双面板各自使用独立纵轴，显示实测减拟合除以 |Z| 的百分比。该圈复残差 RMS 为 0.942%。低频偏差明显，不能单凭全谱均方根判断测量质量。

## 计算与复核

- 以内部最大密度的 5% 作为突出度阈值，取峰的左右基底，重叠区在两峰之间的谷底切分，谷底网格归左窗。对每窗计算 Σ γᵢ Δlnτ，单位 Ω。没有基线扣除。JSON 的 start 包含在窗口内，stop 不包含。边界与未分配内区电阻单列。
- 在参考 λ 的 0.01、0.1、1、10 和 100 倍下重拟合。每档独立检测峰位，同时在参考窗口上计算 fixed_R_ohm。窗口内可能有多个峰或没有局部峰。该分析不能确定反应机制。
- 双 RC 无噪声测试中，12 和 24 Ω 的已知输入恢复为 11.998 和 24.048 Ω。对 [27 条实测谱](STATE-V.md)，各窗、边界与剩余电阻之和与分布积分之差最大为 2.23 × 10⁻¹⁶ Ω 以内。这项检查验证数值记账，实验谱没有峰面积真值。边界电阻占比中位数为 44.1%，全部谱的峰数均随 λ 变化。

## 复现公开数据

下载 [EIS data.zip](https://zenodo.org/records/3633835) 后运行。输出目录须为新目录。脚本复用压缩包完整性校验，输出逐圈检查、两幅图和第 121 圈的配对报告。

```sh
python -m pip install -r requirements-drt.txt matplotlib
python validate_windows.py "EIS data.zip" public-demo > checks.json
```

## 本地 CSV 与可编辑 Origin 工程

```sh
python electrochem.py drt eis.csv --inductance --lambda auto --sensitivity --plot drt.png > drt.json
python electrochem.py kk eis.csv --plot kk.png > kk.json
python diagnostics.py eis.csv --inductance > paired.json
```

单独积分只需运行 drt。--plot 会自动触发五档扫描。diagnostics.py 对同一输入生成包含两种分析的 JSON。仅在需要非负串联电感时添加 --inductance。

Windows 下使用安装了 Origin 与 originpro 的外部 Python 运行。Origin 2021 已实测。输出文件名须未被使用，输入可换成本地 paired.json。使用 UTF-8 JSON，旧 Windows PowerShell 重定向时请显式指定 UTF-8。

```sh
python -m pip install originpro
python origin_export.py public-demo/paired.json public-demo/StateV121.opju
```

导出器新建自动化工程，写入 Residuals、Interior、FullDRT 和 Scan。有内部峰时另写 Areas 并绘制柱状图。FullDRT 保留完整参考分布，Interior 的横坐标为 log₁₀(τ/s)。原生图链接工作表，重开后逐列核对数据、检查曲线数量并导出 PNG。编辑工作表可调整图形，重新反演需重新运行 Python。工程与 JSON 可能含完整谱，默认不纳入 Git。
