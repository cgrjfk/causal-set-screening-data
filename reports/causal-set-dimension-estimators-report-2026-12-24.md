# 因果集维度估计器横评 + 谱维度补面板

**日期：** 2026-12-24
**想法来源：** aily；**执行：** Nyx
**状态：** 完成。**核心结果：朴素谱维度（link 图随机游走）在因果集上校准失败——没有平台、峰值对维度非单调；它作为判别特征能给旧面板补一点真阳性，但不构成维度估计器。最抗造假的单估计器是区间维度 \(d_{\rm int}\) 与高度/link fraction；旧面板对硬假四维的识破率已是 100%（AUC=1.0），推荐最小面板为 \(d_{\rm int}\)+高度+link fraction。**

数据/脚本：`<historical internal path>/hidden_files/dimension-estimators-2026-12-24/`（`estimators.py`、`benchmark.py`、`data/benchmark_results.json`）。未使用克隆仓库 `repo/` 的任何内容；未改主论文/游戏，未提交/推送/联系任何人。

---

## English Abstract

**Benchmarking dimension estimators for causal sets, with a spectral-dimension test.** We compare Myrheim–Meyer dimension \(d_{\rm MM}\), interval dimension \(d_{\rm int}\), midpoint-scaling dimension \(d_{\rm mid}\), height scaling, naive spectral dimension \(d_s\) from random walks on the undirected link graph, and the existing multi-observable panel score, at \(N=128\) (48 samples per ensemble; thresholds set on a calibration half of \(d=4\) sprinklings, evaluated on the held-out half and on fake ensembles). The naive spectral dimension fails calibration: \(d_s(t)\) has no plateau at the sprinkling dimension for \(d=2,3,4,5\) at \(N=128\)–\(512\); its peak is non-monotonic in \(d\) (highest at \(d=3\)) and the return probability saturates within a few steps because the link graph is small-world/expander-like with mean degree growing in \(N\). As a discriminating feature, however, the peak height \(d_s^{\rm peak}\) is useful: adding it to the old panel raises held-out true-positive rate from 0.96 to 1.00 at zero hard-fake false positives. Single-estimator results against hard fakes (random DAG tuned to \(f\approx0.10\), KR bipartite at \(f\approx0.09\), conditional-ensemble snapshots): \(d_{\rm MM}\) is fooled (AUC 0.36, false-positive rate 0.91), while \(d_{\rm int}\), height, and link fraction each achieve AUC 1.00 and FPR 0. The old panel already achieves AUC 1.00 / FPR 0 on hard fakes; the recommended minimal panel is \(d_{\rm int}\) + height + link fraction (AUC 1.00, TPR 1.00). Midpoint dimension is a strong independent estimator (AUC 0.999) but undefined exactly on KR-like structures. Height scaling underestimates dimension badly at accessible \(N\) (\(d_{\rm height}=3.13\) for true \(d=4\)). For the target-blind protocol we recommend: never certify dimension by \(d_{\rm MM}\) alone; require at least one interval-internal estimator plus one global-shape observable; treat undefined \(d_{\rm int}\) as rejection, not missing data; and do not use naive link-graph spectral dimension as a dimension estimator in causal sets.

---

## 1. 问题与方法纪律

筛选四轮的经验是单指标可伪造、多观测量面板有效。本报告把这件事量化：每个估计器单独有多抗造假、谱维度加进面板后识破率提升多少、最小够用面板是什么。

**估计器定义。**

- \(d_{\rm MM}\)：ordering fraction \(f\) 反演 Myrheim–Meyer 公式 \(f(d)=\Gamma(d+1)\Gamma(d/2)/(2\Gamma(3d/2))\)。
- \(d_{\rm int}\)：内部元素数 \(\ge\max(4,N/16)\) 的区间内部 ordering fraction 聚合后同法反演（沿用 pilot 定义）；无足够大区间时无定义。
- \(d_{\rm mid}\)：最大区间的 midpoint 比值 \(r=\max_k\min(|I(i,k)|,|I(k,j)|)/|I(i,j)|\)，\(d_{\rm mid}=-\log_2 r\)（sprinkling 上 \(r\approx2^{-d}\) 量级，校准见 §3）。
- 高度标度：系综层面 \(\langle h\rangle\sim N^{1/d}\) 拟合；单样本高度作为面板特征。
- 谱维度 \(d_s(t)=-2\,d\ln P(t)/d\ln t\)，\(P(t)\) 为无向化图上 lazy 随机游走的平均返回概率，谱方法精确计算（归一化邻接矩阵特征值，\(P(t)=\frac1N\sum_i((1+\lambda_i)/2)^t\)，孤立点修正）。主选 link（cover）图——它是最接近"局域连接"的图；关系图作敏感性对比（更密、饱和更快，\(d_s\) 平台值 \(\approx0.01\)–\(0.05\)，全面更差，下文只报 link 图）。特征量：平台中位 \(d_s^{\rm plateau}\)（\(t\in[4,40]\)）、峰值 \(d_s^{\rm peak}\)（\(t\in[2,40]\) 最大值）及峰位置。
- 旧面板 score：\(d_{\rm MM},d_{\rm int},\) 高度, link fraction, width fraction, nonlocal 相对 d4 校准的标准化 RMS \(z\)（沿用 pilot 的 SD floor）。

**测试集（\(N=128\)，每系综 48 样本）。** 正例：d=2/3/4/5 sprinkling。硬假四维：随机 DAG 调 \(p=0.03\) 使 \(f\approx0.10,d_{\rm MM}\approx4\)；KR 二部 \(p=0.18\) 使 \(f\approx0.09\)；第四轮条件系综快照（`win_W1_n128_sprinkle.snap` 子采样）。其他负对照：KR \(p=0.5\)、层状 K=4/8（层宽抖动）、chain。另有 \(N=64\) 附加集：近四维/近三维/强 link 惩罚假四维的 pilot 快照与 d3/d4 sprinkling。

**阈值纪律。** d4 sprinkling 48 样本对半分：校准半（24）定目标值、面板校准与阈值（校准距离的 90 分位），测试半（24）与全部假系综只评估。指标：AUC（真 d4 测试半 vs 假系综，"离校准目标更近"为正类方向）、硬假四维假阳性率 FPR（阈值下被判为 d4 的比例；估计器无定义计为拒绝）、测试半真阳性率 TPR。误差为样本间标准差。

## 2. 谱维度校准：失败，且失败方式有信息量

d=2/3/4/5 sprinkling、\(N=128/256/512\) 的 \(d_s(t)\) 中位曲线（link 图）：

| \(N\) | d | \(d_s(2)\) | \(d_s(4)\) | \(d_s(8)\) | \(d_s(16)\) | \(d_s(32)\) | 峰值（\(t_{\rm peak}\)） |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 128 | 2 | 1.88 | 2.96 | 3.41 | 2.23 | 0.59 | 3.43（7） |
| 128 | 3 | 1.99 | 3.17 | 2.99 | 0.87 | 0.07 | 3.40（6） |
| 128 | 4 | 1.60 | 1.99 | 1.00 | 0.18 | 0.01 | 1.99（4） |
| 128 | 5 | 0.96 | 0.86 | 0.35 | 0.07 | 0.00 | 0.99（3） |
| 512 | 2 | 2.03 | 3.43 | 4.58 | 3.81 | 1.14 | 4.64（9） |
| 512 | 3 | 2.28 | 4.32 | 6.14 | 1.95 | 0.09 | 6.14（8） |
| 512 | 4 | 2.16 | 3.61 | 2.55 | 0.25 | 0.01 | 3.77（5） |
| 512 | 5 | 1.65 | 1.95 | 0.70 | 0.05 | 0.00 | 2.00（3） |

结论三条：

1. **没有平台。** \(d_s(t)\) 升到峰值后迅速塌到 0（返回概率在几步内饱和到 \(1/N\) 量级）。平台中位（\(t\in[4,40]\)）在 d4、\(N=128\) 只有 0.07。扣除平台的版本 \(d_s\) 单调发散（指数衰减签名），同样无平台。
2. **峰值对维度非单调。** 峰值最高的是 d=3，其次 d=2，d=4 更低，d=5 最低。拿峰值当维度会把三维认成最高维。
3. **机制清楚：link 图非局域。** sprinkling 的 link 平均度随 \(N\) 增长（d4：\(N=128\) 时 8.2，\(N=512\) 时约 22，\(N=1024\) 约 38），长 link 使图呈小世界/扩张图性质，扩散几步就混合完毕。这与 CDT 中三角剖分的局域连接本质不同——谱维度在 CDT 好用、在因果集 link 图上不好用，根源在此。关系图更密，全面更差。

所以朴素谱维度**不能**作为因果集的维度估计器加入面板。但它的曲线特征（峰值、峰位置、平均度）对结构敏感，下节测它作为判别特征的价值。

## 3. 估计器横评（\(N=128\)）

各系综估计器中位值：

| 系综 | \(f\) | \(d_{\rm MM}\) | \(d_{\rm int}\) | \(d_{\rm mid}\) | 高度 | link frac | \(d_s^{\rm peak}\) | 平均度 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| sprinkle d2 | 0.49 | 2.02 | 2.01 | 2.04 | 19 | 0.11 | 3.41 | 6.9 |
| sprinkle d3 | 0.23 | 2.97 | 3.01 | 3.32 | 8 | 0.37 | 3.53 | 10.5 |
| sprinkle d4 | 0.10 | 3.95 | 4.08 | 4.46 | 5 | 0.64 | 2.28 | 8.2 |
| sprinkle d5 | 0.04 | 5.04 | 4.70 | 3.91 | 4 | 0.86 | 0.96 | 4.5 |
| 随机 DAG 假四维 | 0.12 | 3.83 | 2.00 | 2.58 | 9 | 0.24 | 1.99 | 3.5 |
| KR \(f\approx0.09\) | 0.09 | 4.12 | 无定义 | 无定义 | 2 | 1.00 | 4.42 | 11.5 |
| 条件系综 | 0.10 | 4.00 | 无定义 | 无定义 | 2 | 1.00 | 4.50 | 12.7 |
| KR \(p=0.5\) | 0.25 | 2.88 | 无定义 | 无定义 | 2 | 1.00 | 5.18 | 32.0 |
| 层状 K4 | 0.65 | 1.64 | 3.35 | 无定义 | 4 | 0.52 | 5.34 | 41.2 |
| 层状 K8 | 0.80 | 1.34 | 1.82 | 1.58 | 8 | 0.24 | 4.45 | 24.5 |
| chain | 1.00 | 1.00 | 1.00 | 1.02 | 128 | 0.02 | 0.96 | 2.0 |

单估计器判别力（阈值=校准半 90 分位距离；硬假=随机 DAG/KR \(f09\)/条件系综）：

| 估计器 | AUC（全部假） | AUC（硬假） | FPR（硬假） | TPR（测试半） | 评语 |
|---|---:|---:|---:|---:|---|
| \(d_{\rm MM}\) | 0.785 | **0.355** | **0.91** | 0.96 | 被硬假完全骗过，单独用等于没筛 |
| \(d_{\rm int}\) | 0.966 | 1.000 | 0.00 | 0.38 | 最抗造假的维度估计器；无定义本身即拒绝信号；但 d4 方差大（sd 0.34），阈值下 TPR 低 |
| \(d_{\rm mid}\) | 0.971 | 0.999 | 0.00 | 0.56 | 强独立估计器；KR 型上无定义；d5 饱和（3.91） |
| \(d_s^{\rm peak}\) | 0.931 | 0.821 | 0.32 | 0.92 | 不是维度，但有判别力；随机 DAG 与 d4 峰值接近（1.99 vs 2.28）是其盲区 |
| \(d_s^{\rm plateau}\) | 0.872 | 0.801 | 0.41 | 0.83 | 校准失败的直接后果，不推荐 |
| 高度 | 0.986 | 1.000 | 0.00 | 1.00 | 单特征最强之一；但层状 K4 高度同为 4–5、d5 高度 4，单独用会被层状/d5 骗 |
| link fraction | 0.984 | 1.000 | 0.00 | 0.88 | 同上；层状 K4 部分重叠 |
| width fraction | 0.933 | 0.966 | 0.11 | 0.92 | 中等 |
| 平均度（link 图） | 0.969 | 1.000 | 0.00 | 0.83 | 谱维度失败的机制量本身是好特征；d2 部分重叠 |

高度标度（系综拟合 \(N=64\)–\(512\)）：真 d=2/3/4/5 给出 \(d_{\rm height}=1.83/2.35/3.13/3.34\)，系统性严重低估（有限尺寸下高度增长慢于 \(N^{1/d}\)），**不可用作维度估计**，只能作面板特征。

\(N=64\) 附加集（中位）：近四维区域 \(d_{\rm MM}=3.62\)、高度 3.5、link frac 0.84、\(d_s^{\rm peak}=3.36\)（d4 校准 1.37）——谱峰特征在 \(N=64\) 就能把它与真 d4 分开；近三维盆地 \(d_{\rm int}=3.08\) 如实报三维；强 link 惩罚假四维 \(d_{\rm int}=2.51\) 被识破。

## 4. 面板组合与最小面板

| 面板 | AUC（全部） | AUC（硬假） | FPR（硬假） | TPR |
|---|---:|---:|---:|---:|
| 旧面板（6 观测量） | 1.000 | 1.000 | 0.00 | 0.96 |
| 旧面板 + \(d_s^{\rm peak}\) | 1.000 | 1.000 | 0.00 | **1.00** |
| 旧面板 + \(d_{\rm mid}\) | 1.000 | 1.000 | 0.00 | 0.83 |
| \(d_{\rm MM}+d_{\rm int}\) | 0.997 | 1.000 | 0.00 | 0.63 |
| \(d_{\rm int}\)+高度+link | 0.996 | 1.000 | 0.00 | **1.00** |
| \(d_{\rm MM}\)+高度+link | 1.000 | 1.000 | 0.00 | 0.96 |

子集搜索（8 个候选特征、1–5 元子集、对硬假 AUC）：单特征 \(d_{\rm int}\)/高度/link fraction/平均度已达 AUC 1.0——但这是对**已知**硬假的过拟合式结论：高度会被层状 K4 骗（FPR 1.0 对该系综）、link fraction 部分被层状骗、\(d_{\rm int}\) 对层状 K4 有 0.10 FPR。最小面板的选取标准应是跨假类型稳健而非单点 AUC。

**推荐最小面板：\(d_{\rm int}\) + 高度 + link fraction**（AUC 硬假 1.0、全部 0.996、FPR 0、TPR 1.00）。三者分别测区间内部结构、全局时间尺度、局域连接比例，失败模式互不重叠。旧面板 + \(d_s^{\rm peak}\) 是完整版推荐：识破率已满格，谱峰的增益体现在 TPR 0.96→1.00（少误杀真 d4），不是识破率本身——旧面板对硬假本就 100% 识破。\(d_{\rm mid}\) 适合做留出验证观测量（独立机制、强判别），不建议进发现面板（d5 饱和、KR 无定义、方差大）。

计算成本：全部估计器在 \(N=128\) 单样本毫秒–十毫秒量级（谱特征需一次特征分解，\(O(N^3)\)，\(N=512\) 约 1 秒/样本）；面板成本可忽略，瓶颈永远是采样平衡而非筛选。

## 5. 对主论文 target-blind 协议的建议

1. **禁止单 \(d_{\rm MM}\) 认证维度。** 它对调 \(f\) 的假四维 FPR 0.91、AUC 低于随机（0.355）——硬假比真 d4 还"四维"。协议文本应明文要求至少一个区间内部估计器（\(d_{\rm int}\) 或 \(d_{\rm mid}\)）加一个全局形状观测量（高度或 link fraction）。
2. **\(d_{\rm int}\) 无定义 = 拒绝，不是缺失数据。** KR/条件系综上 \(d_{\rm int}\) 100% 无定义，这本身是最强的拒绝信号；协议的候选保留规则应把"无大区间"写成显式淘汰条件，避免 score 计算跳过 NaN 后被其他观测量稀释（旧 score 的跳过逻辑在 \(N=64\) 近四维快照上正是如此，\(d_{\rm int}\) 全无定义却仍能算出 score）。
3. **谱维度不要进协议的维度证据链。** 朴素 link 图谱维度在因果集上校准失败（无平台、峰值非单调、机制为 link 非局域）。若将来用谱方法，须用 d'Alembertian 型扩散并重新校准；\(d_s^{\rm peak}\) 可作辅助判别特征，但须标注"非维度"。
4. **留出观测量首选 \(d_{\rm mid}\)。** 机制与 \(d_{\rm int}\) 独立（最大区间 midpoint 结构 vs 区间内部 \(f\)），AUC 硬假 0.999，适合 discovery/留出分工中的留出位。
5. **阈值用校准集定、测试集只评估**的做法应写进协议执行细则；本报告的对半分结果显示旧面板阈值下 TPR 0.96、FPR 0，阈值没有过拟合迹象，但样本量（校准 24）只够支撑量级结论，正式执行（\(N=256\) 保留规则）应加大校准集并预注册阈值。

## 6. 局限

- \(N=128\) 为主，谱校准到 \(N=512\)；更大 \(N\) 谱峰趋势（峰值随 \(N\) 增长、峰位置右移）不改变"无平台"结论的方向，但未测 \(N\ge1024\) 的完整横评。
- 假系综是已知类型；对未知造假方式的稳健性靠失败模式不重叠的面板设计论证，非测量。
- 校准/测试各 24 样本，AUC=1.0 的置信下限约为 0.9 量级；结论的量级（谁骗得过、谁骗不过）稳健，精确 FPR 需更大样本。
- sprinkling 为球形截断（diamond）系综，与四轮一致；其他截断形状的校准偏差未测。

---

**总评：** 谱维度这条路在因果集 link 图上走不通，原因和筛选四轮的教训同源——因果集的连接是非局域的。好消息是旧面板本就够硬：硬假四维识破率 100%，最小三元面板即可。横评的真正产出是把"单指标可伪造"从经验变成带 AUC/FPR 的数字，并给协议留出位选好了 \(d_{\rm mid}\)。
