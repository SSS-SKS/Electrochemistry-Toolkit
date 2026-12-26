# 从仪器文本到跨工况 DRT

![Intervals, cycles and different cells](tracking.png)

图 a 为 25C01 第 121 圈。红点表示原谱积分，蓝线表示固定窗口 95% Bootstrap 百分位区间。图 b 追踪同一电芯的 27 条谱，黑圈表示匹配存在多个候选。图 c 比较 25C01、35C01 和 45C01 第 121 圈。连线仅表示相邻工况按时间常数匹配，颜色会重复使用。三个电芯的差异不能单独归因于温度。

## 从单谱估计积分区间

```sh
python -m pip install -r requirements-drt.txt matplotlib
python series.py spectrum.csv --inductance --lam 1e-5 --draws 1000 --seed 42 > intervals.json
```

采用 wild bootstrap。对每个频率独立抽取一个等概率正负号，实部和虚部残差使用同一符号，叠加到拟合阻抗，重新执行非负反演。对每个[固定窗口](DIAGNOSTICS.md)计算积分分布的 2.5% 和 97.5% 分位数。任一拟合失败即中止。固定 λ、频率网格、窗口和电感选项。区间未计入跨频残差相关性、选峰、选参和模型偏差，不保证真实参数的覆盖率。

对第 121 圈进行 1,000 次重拟合。第五窗积分 0.323 Ω，条件区间为 0.309 至 0.389 Ω，重采样中位数为 0.353 Ω。原谱估计与重采样中位数有偏移。第六和第七窗区间下限均为零。尤其在低频残差有结构时，应结合 [Lin-KK 和 λ 扫描](DIAGNOSTICS.md)判断。

## 多谱追踪与 Origin

```sh
python series.py a.csv b.csv c.csv --conditions 25 35 45 --lam 1e-5 --gate 0.25 --inductance > temperatures.json
python origin_map.py temperatures.json temperatures.opju --ylabel Temperature
```

支持标准 CSV 及下方两种仪器文本。多个输入按数值工况升序排列，缺省按文件顺序从 1 编号。要求相同时间网格，共用一个 λ。相邻条件按 log₁₀ τ 距离进行一对一分配，在 0.25 decade 门限内优先匹配更多峰，再最小化总距离。未匹配峰结束，后续出现的峰重新编号。存在竞争的连接标记 ambiguous。分裂、合并或峰交叉时需人工复核。匹配不证明反应机制相同。

![Native Origin contour of cell 25C01](origin-map.png)

Origin 2021 实测。使用装有 originpro 和 NumPy 的外部 Windows Python。仅等间距工况可写入该矩阵，非等间距直接报错。X 为 log₁₀(τ/s)，Y 为工况，Z 为 γ(ln τ)，单位 Ω。沿时间轴两端各排除四格，完整密度保留在 JSON。上图由 27 × 112 个内部网格值生成，紫色为高值。行间颜色是绘图插值。工程保存后重开并核对矩阵和坐标。请使用新文件名。

## 仪器文本转换

```sh
python instruments.py spectrum.DTA > gamry.csv
python instruments.py spectrum.mpt > biologic.csv
```

根据表头识别单次扫频，仅输出 f_Hz、Zreal_ohm、Zimag_ohm。Gamry 读取 ZCURVE 的 Hz 和 ohm 列，保留 Zimag 符号。EC-Lab ASCII 识别 Im(Z) 或 −Im(Z)，将后者取反。支持制表符、点或逗号小数。拒绝已标记中止的测量、缺失列、重复频率与多循环混合表。二进制 MPR 不在支持范围。Windows 重定向请使用 UTF-8。

从 [impedance.py 固定提交的 data 目录](https://github.com/ECSHackWeek/impedance.py/tree/e175ad2b2ce66006423038480cc8ce4d899d7886/data) 取得原始文件，保留换行符，执行 `python validate_formats.py data`。程序校验四个样例的 SHA-256，逐行比对频率，并用文件中的独立模值、相位列核对解析结果。

| 文件 | 频点 | 模值最大相对偏差 | 最大相位偏差 |
|---|---:|---:|---:|
| exampleDataGamry.DTA | 72 | 6.19 × 10⁻⁷ | 1.63 × 10⁻⁵ ° |
| exampleDataBioLogic.mpt | 43 | 1.02 × 10⁻⁷ | 1.42 × 10⁻⁶ ° |

exampleDataGamryABORT.DTA 与 exampleDataBioLogic_MissingFreq.mpt 均按预期拒读。样例用于格式验证，未用于电芯分析。

## 复现实验图

下载 [Zhang 等的公开实验数据](https://zenodo.org/records/3633835) 中的 EIS data.zip。两图使用 State V，固定 λ = 10⁻⁵ 并包含串联电感，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 发布。代码采用 MIT 许可。脚本校验原包，输出到新目录。

```sh
python validate_series.py "EIS data.zip" demo
python plot_series.py demo tracking.png
python origin_map.py demo/cycles.json demo/StateV-DRT.opju --ylabel Cycle
```

整个流程在本地运行。JSON 和 OPJU 内含分析数据，Origin 导出的 PNG 可能包含作者信息。分享前请核查文件及元数据。
