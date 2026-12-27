# 一条阻抗谱能分出几个过程？

[打开交互示例](https://sss-sks.github.io/SSS-SKS/eis/) · [Streamlit 源码](app.py) · [联合模型](joint_rq.py)

在线示例切换同一条公开谱的三组预计算结果。分析自己的单谱请在仓库根目录启动本地应用，Python 3.12 可用。

```sh
python -m pip install -r requirements-app.txt
python -m streamlit run app.py --server.address=127.0.0.1 --server.maxUploadSize=2 --browser.gatherUsageStats=false
```

在浏览器打开 http://127.0.0.1:8501 。CSV 首行为 `f_Hz,Zreal_ohm,Zimag_ohm`，用带符号的虚部。也可使用 Gamry ZCURVE 或 BioLogic EC-Lab 文本单扫。支持 12–2000 个不同正频率、2–15 个数量级。应用不将上传文件写入项目或调用外部分析服务。下载的 JSON 包含输入点。共享服务器能接触上传内容，未发表数据请在本地处理。

## 一个模型同时给出电路与分布

串联电阻、电感及 1–3 个 RQ 共用一次复阻抗似然。支路阻抗为 R / [1 + (jωτ₀)ⁿ]。对应的分布按自然对数时间定义。

$$
\gamma(\ln\tau) = \frac{R\sin(\pi n)}{2\pi[\cosh(n\ln(\tau/\tau_0))+\cos(\pi n)]}
$$

全时间域上积分得到 R，有限图窗可能截掉尾部。测试通过数值积分检查总面积，并用 Debye 核重建复阻抗。灰色 NNLS 曲线为 λ = 0.1 的独立对照，不作为第二份观测。宽峰或重叠峰可导致多个支路只形成一个总峰。

假设实、虚部噪声独立等方差，默认标准差为实部跨度的 1%。经验先验用实部跨度、负虚部峰频和高频尺度定位。ln R 与 ln τ 的高斯标准差分别为 2 和 5。n = 0.3 + 0.695 sigmoid(u)，u 服从均值 1、标准差 1.8 的高斯分布。多起点求 MAP，以含先验的雅可比矩阵计算局部协方差 (JᵀJ)⁻¹，默认抽取 1000 组参数，种子 42。逐次按时间排序，同时传播至支路面积、中心时间和总分布。表中为中位数，阴影为逐点 2.5%–97.5% 分位区间，不涵盖模型阶数选择或其他后验峰。

## 公开谱检查

[原始数据与许可](https://mostwiedzy.pl/en/open-research-data/eis-measurements-at-different-po2-for-prox-oxygen-electrode-symmetrical-measurements,807011726826336-0) · Bartłomiej Lemieszek (2025)，[DOI](https://doi.org/10.34808/a7qc-sx44)，[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。prox_demo.json 仅含 450 °C、5% 氧浓度下 ≤50 kHz 的 42 行频率、面积归一化实部和虚部，单位为 Hz 和 Ω cm²。已移除仪器路径和文件头。演示页与衍生图表沿用 CC BY 4.0，程序采用 MIT 许可。

| 支路数 | 复残差 RMS / 实部跨度 | 解读 |
|---|---:|---|
| 1 | 3.498% | 高频肩部仍有偏差 |
| 2 | 0.665% | 时间中位数为 0.685 和 27.55 ms |
| 3 | 0.323% | 最快支路时间中心可能超出频带 |

这是同谱拟合残差。跨温度预测另见[独立留出验证](ARC.md)。先看频率残差与时间区间，再结合温度、气氛及独立实验判断反应过程。
