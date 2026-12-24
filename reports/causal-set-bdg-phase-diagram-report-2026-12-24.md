# BDG 相图全图：无限制系综 BDG2/BDG4 随 β 的相结构（2026-12-24）

> ⚠️ **更正警告 / CORRECTION — μ-umbrella ΔF 数值已撤回，请勿定量引用。**
> 本报告中的 μ-umbrella 占据率法自由能差 \(\Delta F\) 数值已被后续运行证伪：同一参数下短跑/长跑给出符号不稳定的结果（界面被初始化奇偶钉住、不迁移）。这些数值仅保留作审计轨迹，**只能作定性指示，不可定量引用**。定性结论（无稳定流形相、稀疏支权重随 \(N\) 塌缩）不依赖这些数值，依据是：双初始化滞回、亚稳分支结构、严格筛选通过率为零、条件系综典型构型为 KR 熵结构、以及 \(N^2\) 惩罚/熵—致密夹击机制。详见综合报告文末更正注与论文 §6。
> **EN:** The μ-umbrella \(\Delta F\) values in this report are **superseded**: the occupancy method was falsified by later runs (sign instability at fixed parameters; the interface is pinned by initialization parity). They are retained only as an audit trail and **must not be cited quantitatively** — qualitative indication only. The qualitative conclusions rest on hysteresis, metastable-branch structure, zero strict pass rates, the KR conditional-ensemble structure, and the \(N^2\)-penalty / entropy–dense-pincer mechanisms. See the correction note in the synthesis report and §6 of the manuscript.

## English Abstract

We map the phase structure of the unrestricted (naturally labelled, Euclideanized) causal-set ensemble along the BDG2 $(-2,4,-2,0)$ and BDG4 $(-1,9,-16,8)$ action directions, weight $\exp(\beta S)$, for $N=64,96,128$ and $\beta$ up to 1.5, with empty/chain dual initialization and the minimal panel ($d_{\rm int}$ + height + link fraction, $d_{\rm mid}$ held out, $d_s^{\rm peak}$ as a feature, $f/d_{\rm MM}$ recorded only). Two metastable branches coexist over almost the whole $\beta$ range: an entropy/KR branch ($f\approx0.22$–0.36, height 2–4, $d_{\rm int}$ undefined) that deforms into a layered-sparse branch at strong coupling, and a dense/layered branch that collapses toward a near-total order ($f\to0.99$, height $\sim N/2$, $d_{\rm int}\approx1.0$) and freezes (acceptance $\approx0$). The chain branch collapses at a spinodal-like $\beta_{\rm sp}\approx0.04$–0.05 (BDG4) and $\approx0.14$–0.18 (BDG2), weakly decreasing with $N$. Hysteresis, a persistent branch gap in $f$, and interface swap acceptance of 0.004–0.02 indicate a first-order transition, but the equilibrium $\beta_c(N)$ could **not** be pinned: $\mu$-umbrella occupancy boundaries are pinned by initialization parity and do not migrate on accessible timescales (verified at $\beta=0$, where both branches are stable for $\mu=0.15$–0.35 at $N=128$), so $\Delta F$ estimates from this method—including, by implication, the stage-3 value $\Delta F\approx+290$—must be treated as unreliable. The strong-coupling dense branch is sampling-inaccessible; no manifoldlike phase appears anywhere. Unlike dimensionally restricted ensembles (Cunningham & Surya), where the entropy-dominated phase is manifold-like, here the entropy phase is KR/non-manifoldlike because restriction removes the KR configurations that dominate the unrestricted counting.

## 1. 方法

- 系综：自然标记偏序集，权重 $\exp(\beta S)$，$S=\sum c_kN_k$；BDG2 $c/\beta=(-2,4,-2,0)$，BDG4 $c/\beta=(-1,9,-16,8)$。欧氏化结论不外推洛伦兹量子动力学。
- 扫描：BDG4 $\beta\in\{0,0.01,\dots,0.06,0.08,0.10,0.15,0.20,0.30,0.50,0.80,1.20,1.50\}$（16 点），BDG2 $\beta\in\{0,0.02,0.04,0.07,0.10,0.14,0.18,0.24,0.30,0.40,0.60,0.90,1.20,1.50\}$（14 点）；$N=64/96/128$，empty/chain 双初始化，共 90 点。提议数 $N=64/96/128$ 分别 50万/40万/32万（burn-in 1/4），修正的 addable/cover 核（详细平衡已验证，见 Lean 伴随稿）。
- 相判定：最小面板 $d_{\rm int}$+高度+link fraction，$d_{\rm mid}$ 留出，$d_s^{\rm peak}$ 特征，$f/d_{\rm MM}$ 仅记录（$d_{\rm MM}$ 禁单用，见估计器横评报告）。
- $\Delta F$ 尝试：$\mu$-umbrella PT（权重加 $\mu n_{\rm related}$）+ 分支 TI，分支阈值 $f=0.45$（敏感性 0.40/0.50，及与第三阶段对比的 0.25）。短跑（700 sweeps，27 副本）、长跑（3000 sweeps，15 副本，$\mu\in[-0.20,0.15]$）与 $\beta=0$ 锚点检验均做了，结果见 §4——方法失效，如实报告。
- 数据/脚本：`<historical internal path>/hidden_files/bdg-phase-diagram-2026-12-24/`（scan.py / mu.py / mu_long.py / analyze_scan.py / figures.py，data/scan、data/mu、data/mu_long）。

## 2. 相结构：两条亚稳支全程共存

![f vs beta](causal-set-bdg-phase-diagram-f-beta.png)

**熵/KR 支（empty 初始化）**：$\beta=0$ 时 $f\approx0.22$–0.26、高度 2.1–3.1、link fraction $\approx1.0$、$d_{\rm int}$ 无定义、$d_{\rm MM}\approx3.0$（假 3 维，面板正确拒绝）。随 $\beta$ 增大形变为**层状稀疏支**：高度钉在 $\approx4$，$f\approx0.22$–0.38，link fraction 降至 0.5–0.6，$d_{\rm int}$ 始终无定义，$d_s^{\rm peak}\approx4.4$–5.1。强耦合下这条支的 $\langle S\rangle/N^2$ 达 +0.35（BDG4 $\beta=1.5,N=128$），高于 chain 支的 +0.15——即 empty 支找到的作用量最优结构优于冻结的近全序。

**致密/层状支（chain 初始化）**：低 $\beta$ 时为中间层状结构（$f\approx0.35$–0.56、高度 4–10、$d_{\rm int}\approx2.8$–3.6、$d_{\rm mid}\approx2.6$–5.0、link fraction 0.27–0.42；面板量貌似 3 维但 $f$/高度与任何 sprinkling 不符，不是流形像）。越过塌缩点后冲向近全序：$f\to0.97$–0.99、高度 $\sim N/2$（$N=128$ 时 65–70）、$d_{\rm int}\approx1.04$、link fraction $\approx0.02$–0.04、$d_s^{\rm peak}\approx1.7$–1.9，并冻结（接受率 $\approx0.00$）。

**没有任何 $\beta$、任何 $N$、任何初始化出现流形像相**（严格面板通过率全程为零，与第三阶段一致）。

### 表 1：N=128 代表点（f：empty/chain；h：高度；acc：接受率）

| 方向 | β | f | h | acc | 支归属 |
|---|---|---|---|---|---|
| BDG4 | 0 | 0.221/0.514 | 2.2/5.0 | 0.98/0.97 | KR / 中间 |
| BDG4 | 0.02 | 0.224/0.508 | 3.5/7.0 | 0.97/0.89 | KR / 中间 |
| BDG4 | 0.04 | 0.225/0.543 | 3.2/9.9 | 0.95/0.63 | KR / 中间（塌缩前） |
| BDG4 | 0.05 | 0.236/0.803 | 4.0/17.8 | 0.91/0.33 | KR / 致密 |
| BDG4 | 0.10 | 0.259/0.972 | 3.0/54.0 | 0.89/0.04 | 层状稀疏 / 近全序冻结 |
| BDG4 | 0.50 | 0.268/0.988 | 4.0/66.5 | 0.58/0.00 | 层状稀疏 / 不可达 |
| BDG4 | 1.50 | 0.224/0.989 | 4.0/69.0 | 0.39/0.00 | 层状稀疏 / 不可达 |
| BDG2 | 0 | 0.216/0.562 | 2.4/6.1 | 0.98/0.98 | KR / 中间 |
| BDG2 | 0.04 | 0.220/0.471 | 4.0/7.2 | 0.96/0.95 | KR / 中间 |
| BDG2 | 0.10 | 0.223/0.401 | 3.9/6.2 | 0.90/0.80 | KR / 中间 |
| BDG2 | 0.14 | 0.232/0.417 | 3.8/7.0 | 0.88/0.65 | KR / 中间（塌缩前） |
| BDG2 | 0.18 | 0.235/0.766 | 4.0/16.0 | 0.81/0.50 | KR / 致密 |
| BDG2 | 0.24 | 0.256/0.857 | 4.0/23.2 | 0.72/0.24 | 层状稀疏 / 致密 |
| BDG2 | 0.60 | 0.221/0.978 | 4.0/57.5 | 0.54/0.00 | 层状稀疏 / 不可达 |
| BDG2 | 1.50 | 0.240/0.987 | 4.0/67.0 | 0.06/0.00 | 层状稀疏（近冻结）/ 不可达 |

全 90 点数据见 `data/scan_summary.json`。双初始化一致（$|\Delta f|<0.03$）仅 1/90 点（BDG2 $\beta=0.07,N=64$）；其余全是滞后区——这本身就是相图的主要特征。

## 3. 塌缩点 β_sp(N) 与漂移

chain 支 $f$ 跳变（中间→致密）的 $\beta$ 区间：

| 方向 | N=64 | N=96 | N=128 |
|---|---|---|---|
| BDG4 | 0.04–0.06（f 0.38→0.69） | 0.04–0.05（0.46→0.75） | 0.04–0.05（0.54→0.80） |
| BDG2 | 0.14–0.24（0.35→0.71） | 0.14–0.18（0.44→0.66） | 0.14–0.18（0.42→0.77） |

即 $\beta_{\rm sp}({\rm BDG4})\approx0.045$、$\beta_{\rm sp}({\rm BDG2})\approx0.16$，随 $N$ 增大弱减小（塌缩更陡、略提前），量级 $\Delta\beta_{\rm sp}\lesssim0.01$（BDG4）/ $\lesssim0.05$（BDG2）。这是 **spinodal 式塌缩点，不是已测准的平衡 $\beta_c$**（见 §4）。分支 $\Delta\langle S\rangle/N^2$（chain−empty）在塌缩点附近冲高（BDG4 $N=128$：$\beta=0.04$ 时 +0.24，0.05 时 +0.40），强耦合转负（empty 支作用量反超冻结 chain 支）：

![delta S vs beta](causal-set-bdg-phase-diagram-deltaS-beta.png)

## 4. ΔF 与 β_c：方法失效，如实标注（重要）

$\mu$-umbrella 占用率定 $\mu^*$ 的方法在本系综**不可靠**，证据：

1. 短跑（700 sweeps）与长跑（3000 sweeps）给出的 $\mu^*$ 互相矛盾：BDG4 $\beta=0.04,N=128$ 短跑 $\mu^*\approx-0.0125$、$\Delta F\approx+32$；长跑 $\mu^*\approx+0.0125$、$\Delta F\approx-17$；第三阶段（1500 sweeps、阈值 0.25）$\mu^*\approx-0.09$、$\Delta F\approx+290$。符号都不稳定。
2. 界面交换接受率仅 0.004–0.02，label round trips 为 0；占用率边界被 mixed 初始化的奇偶界面钉住，在可达时间内不迁移到平衡位置。
3. $\beta=0$ 锚点检验：$\mu$ 阶梯（$-0.1$ 到 $0.7$）界面在所有 $N$ 都恰好停在初始化奇偶界面（$\mu=0.30/0.35$ 之间）；单副本双初始化在 $\mu=0.15$–0.35、$N=128$、5000 sweeps 下两支都稳定（empty $f\approx0.25$–0.27，chain $f\approx0.66$–0.73），无一翻转。势垒大到平衡 $\mu^*$ 在本采样器/时间尺度内不可定位。

**推论**：平衡 $\beta_c(N)$ 本轮**未能测准**，不报伪精确值；只能给出 spinodal 塌缩点 $\beta_{\rm sp}$（§3）作为相变区的定位（平衡 $\beta_c$ 应在其附近或以下，方向不确定）。同时，**第三阶段 $\Delta F\approx+290$（BDG4 $\beta=0.04,N=128$）所用同一方法，其数值同样不可靠**——定性结论（致密支在该 $\beta$ 强势、稀疏支权重被压低）有扫描滞后与 $\Delta\langle S\rangle$ 冲高支持，但 $+290$ 这个数不应再引用。负结果综合报告中依赖该数值的表述应降级为定性。筛选四轮的其余结论（严格通过率全零、条件系综 KR 结构、面板横评）不依赖 $\Delta F$ 数值，不受影响。

## 5. 相变阶数：一级

证据一致指向一级相变（而非连续/crossover）：(i) 双初始化滞后覆盖几乎全部 $\beta$（89/90 点不一致），支间 $f$ 间隙不随 $\beta$ 闭合；(ii) chain 支塌缩是跳变（$\Delta f\approx0.3$ 在一个网格步内），且随 $N$ 变陡；(iii) $\mu$ 界面交换率被压低到 0.004–0.02、round trips 为零，势垒随 $N$ 不消失；(iv) $\beta=0$ 时 $\mu$ 方向两支共存区间宽达 $\Delta\mu\ge0.2$。比热式涨落 $C/N={\rm Var}(\beta S)/N$ 在亚稳支内被稀有跳变主导、数值不稳定（如 BDG4 $\beta=0.8,N=128$ empty 支 $C/N\approx3200$），不作标度证据使用——如实标注。

## 6. 强耦合角可达性

- BDG4 $\beta\ge0.3$、BDG2 $\beta\ge0.6$（$N=128$）：chain 支接受率 $\approx0.00$，**致密支采样不可达**（冻结在近全序，未必是该支的平衡结构；$f\approx0.7$ 的层状最优结构够不着）。该区域平衡相归属**未知**，不外推。
- empty 支强耦合仍可动但变慢：BDG4 $\beta=1.5,N=128$ 接受率 0.39；BDG2 $\beta=1.5$ 仅 0.06，接近冻结。
- 因此 $\beta=O(1)$ 角的结论仅限：层状稀疏支存在且作用量高于冻结近全序；无流形像结构出现；平衡胜负未定。

## 7. 与文献对照（dimensionally restricted）

Cunningham & Surya, “Dimensionally Restricted Causal Set Quantum Gravity: Examples in Two and Three Dimensions”, arXiv:1908.11647, *Class. Quantum Grav.* 37, 054002 (2020)：在 $d=2$（$S^1$ 拓扑）/$d=3$（$T^2$）的限制样本空间（平直背景 latticisation 的因果嵌入生成）中，发现作用量主导相（层状、高连通）与熵主导相之间的相变；熵主导相在限制空间内是**流形像**的，性格与 2-order 结果相似（以上为摘要级结论，未逐项核对正文细节，不确定处不展开）。

异同：
- **同**：两边都有熵相↔作用量/层状相的一级式竞争，层状高连通结构是作用量相的共同面貌；本结果 chain 支塌缩后的近全序可看作层状相的极端形态。
- **异（关键）**：无限制系综的熵相是 KR 非流形像（$d_{\rm int}$ 无定义、高度 2–4），不是流形像。原因不在动力学而在计数：dimensional restriction 把 KR 构型从样本空间中删掉，熵相才被迫流形像；无限制时 KR 以压倒性数目胜出。这与筛选四轮的负结果同源——障碍在构型计数本身，换作用量方向（BDG 抵消型）也绕不过去。
- **异**：限制系综的相变 $\beta_c$ 可定位（样本空间小得多、势垒可控）；无限制系综势垒大到 $\beta_c$ 在本方法下不可测（§4），这是无限制问题本身的难度，不是数值疏忽。

## 8. 结论

1. 相图：熵/KR→层状稀疏支与中间→致密/近全序支全程共存滞后；无流形像相；强耦合致密支不可达、平衡未定。
2. 塌缩点 $\beta_{\rm sp}\approx0.045$（BDG4）/ $\approx0.16$（BDG2），随 $N$ 弱减小；平衡 $\beta_c(N)$ 未测准（方法失效已定位），不报伪值。
3. 一级相变证据充分（滞后、跳变、界面压低、$\mu$ 共存宽）。
4. 附带纠错：第三阶段 $\Delta F\approx+290$ 数值不可靠，应降级为定性；四轮负结果其余部分不受影响。
5. 与 Cunningham & Surya 的差异归结为计数：限制删 KR，熵相才流形像；无限制则 KR 胜出——再次指向「加结构」（CDT 式层限制/限制样本空间）而非「换作用量」。

*范围声明：自然标记、欧氏化、$N\le128$、$\beta\le1.5$；不外推洛伦兹量子动力学、无标记测度或 $N\to\infty$。*
