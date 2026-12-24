# 筛选动力学找四维流形相：一个负结果

> ⚠️ **更正警告 / CORRECTION — μ-umbrella ΔF 数值已撤回，请勿定量引用。**
> 本报告中的 μ-umbrella 占据率法自由能差 \(\Delta F\) 数值已被后续运行证伪：同一参数下短跑/长跑给出符号不稳定的结果（界面被初始化奇偶钉住、不迁移）。这些数值仅保留作审计轨迹，**只能作定性指示，不可定量引用**。定性结论（无稳定流形相、稀疏支权重随 \(N\) 塌缩）不依赖这些数值，依据是：双初始化滞回、亚稳分支结构、严格筛选通过率为零、条件系综典型构型为 KR 熵结构、以及 \(N^2\) 惩罚/熵—致密夹击机制。详见综合报告文末更正注与论文 §6。
> **EN:** The μ-umbrella \(\Delta F\) values in this report are **superseded**: the occupancy method was falsified by later runs (sign instability at fixed parameters; the interface is pinned by initialization parity). They are retained only as an audit trail and **must not be cited quantitatively** — qualitative indication only. The qualitative conclusions rest on hysteresis, metastable-branch structure, zero strict pass rates, the KR conditional-ensemble structure, and the \(N^2\)-penalty / entropy–dense-pincer mechanisms. See the correction note in the synthesis report and §6 of the manuscript.

## 因果集广义作用量族四轮筛选的综合报告

**日期：** 2026-12-24
**想法来源：** aily；**执行：** Nyx
**状态：** 四轮完成，项目收尾。结论为负结果：在自然标记测度、欧氏化平衡系综、区间丰度线性作用量 \(S=\sum_{k=1}^{4}c_kN_k\) 的已探索子空间内，不存在使四维（或三维）流形样构型成为稳定典型相的参数区域；流形样构型的平衡权重随 \(N\) 指数塌缩，且其根源在构型计数本身——即使把 ordering fraction 强行钉在四维值，条件典型构型仍是 Kleitman–Rothschild 型熵结构。

---

## English Abstract

**Screening dynamics for a four-dimensional manifold phase in causal sets: a negative result.** We ask whether a simple generalized action \(S=\sum_{k=1}^{4}c_kN_k\), built from interval abundances \(N_k\), can make four-dimensional manifoldlike causal sets typical rather than rare, with typicality surviving as \(N\) grows. Working in the Euclideanized equilibrium ensemble over naturally labelled posets, with an exactly validated addable/cover Metropolis–Hastings sampler and a multi-observable screener calibrated against sprinklings and negative controls, we report four rounds of tests. (1) A scan at \(N=64\) finds an equilibrated near-four-dimensional region (\(d_{\rm MM}\approx3.6\), \(f\approx0.137\), strict pass rate \(\le3\%\)) tight against a first-order-like boundary, and a cleaner near-three-dimensional basin; \(N=128\) is strongly hysteretic. (2) Parallel tempering with a \(\mu\)-umbrella ladder and branch thermodynamic integration measures the sparse–dense free-energy difference: for the near-4D direction \(\Delta F=F_{\rm sparse}-F_{\rm dense}\) flips from \(\approx-39\) at \(N=64\) to \(\approx+420\) at \(N=128\) (sparse weight \(\sim e^{-420}\), pass fraction \(P_N\approx0\)); the near-3D basin likewise gives \(\approx+450\), and \(c\propto1/N\) scaling remains dense-dominated (\(+40\) to \(+55\)). The collapse mechanism is the \(O(N^2)\) interval count of the sparse branch penalized by all-negative coefficients. (3) BDG-style sign-alternating (cancelling) actions remove the \(N^2\) penalty on matched-dimension sprinklings, but the competition becomes the \(O(N^2)\)-entropy KR phase versus the dense branch: 74 points at \(N=64\) all have strict pass rate 0, and at \(N=128\), \(\Delta F\approx+290\) (BDG4) and \(\approx+429\) (a linear-programming-designed moment-cancelling direction); the sparse branch itself is entropy-like, so manifoldlike configurations do not even form a metastable branch. (4) In the conditional ensemble with ordering fraction pinned to the 4D sprinkling value \(f\approx0.09\), the typical configuration is still a height-\(\approx2\) bipartite KR structure (at \(N=128\): link fraction \(1.000\) vs.\ calibration \(0.651\), interval dimension undefined, panel score median \(3.8\), strict pass \(0/9600\) snapshots), drifting away from four-dimensionality as \(N\) grows; even sprinkling initializations collapse back to KR. We conclude that within the explored action family, measure, and \(N\le128\), there is no stable manifold phase (hypothesis H0 strengthened; H1/H3 hold only as finite-size phenomena; H2 rejected), and that the obstruction lies in configuration counting itself. Not excluded are the \(\beta=O(1)\) strong-coupling corner (sampling-inaccessible), actions with \(N_{5+}\) or non-interval terms, the unlabelled measure, layer-restricted (CDT-style) ensembles, growth dynamics, and Lorentzian quantum summation.

---

## 1. 问题与思路

### 1.1 从筛构型到筛动力学

出发点是 aily 的一个问题：既然找不到能自然推出有效四维时空的因果集动力学，能否反过来把四维样构型"筛选"出来？

只筛单个构型在技术上平凡——任一非空筛选条件都定义一个条件系综——但解释力弱：如果四维样构型在原系综中指数稀有，筛选只是条件化或人择选择，不解释动力学为何产生它们。因此本项目把问题升级为**筛选动力学**：搜索广义作用量参数

\[
S_c(C)=\sum_{k=1}^{4}c_kN_k(C),\qquad \text{权重}\propto e^{S_c(C)},
\]

其中 \(N_k\) 是内部含 \(k-1\) 个元素的关系数（区间丰度），BDG 作用量只是参数空间中的一个点（BDG2 \(=(-2,4,-2,0)\)、BDG4 \(=(-1,9,-16,8)\)，常数项 \(+N\) 不影响采样，略去）。成功标准不是采到个别 \(d_{\rm MM}\approx4\) 的构型，而是存在有限宽度的参数区域，使严格筛选通过率

\[
P_N(c)=\Pr_{C\sim\pi_{N,c}}[\,C\text{ 通过多观测量流形样筛选}\,]
\]

随 \(N\) 增大不塌缩、参数区域不漂移或收缩成精细调节点。这把问题从"大海捞针"变成"寻找一个相"，并且可证伪：\(P_N\) 塌缩或候选盆地随 \(N\) 消失即否定。

### 1.2 假设与纪律

方案预先声明四个假设：**H0** 不存在稳定流形相；**H1** 存在有限尺寸候选盆地但非连续统相；**H2** 存在候选四维流形相（\(P_N\) 保持 \(O(1)\)、多尺度维度一致、留出观测量通过）；**H3** 存在非四维稳定连续统样相。

纪律上沿用主论文的 target-blind 协议框架：本项目是该协议内的一个执行引擎，不是新协议。两条路线分开报告——target-aware（拿四维校准定位候选区域，工程性搜索）与 target-blind（不指定维度、先发现平衡盆地再识别维度）；只有后者或通过严格留出验证的前者才支持"涌现"解释。嵌入（embedding）与 Einstein 方程不参与候选选择。未平衡的运行一律不作发现，只作相图/滞后记录；条件观测量（某一支内部的平均）不冒充典型相。

### 1.3 四轮的逻辑链

四轮不是重复扫描，而是逐级收紧的问题：

1. **Pilot 扫描**：参数空间里有没有平衡的流形样区域？（有，近四维与近三维各一，但 \(N=128\) 未平衡、未判定。）
2. **Parallel tempering 测自由能**：这些区域的稀疏支在 \(N=128\) 还占多少权重？（塌缩到 \(e^{-420}\) 量级；机制是全负系数的 \(N^2\) 惩罚。）
3. **BDG 式抵消型作用量族**：换掉塌缩机制后，流形相是否存在？（抵消成立，但熵相与致密支两面夹击，连亚稳支都没有。）
4. **条件系综**：抛开动力学，把 \(f\) 强行钉在四维值，构型空间本身站在哪边？（KR 熵结构；根源在计数。）

## 2. 方法与可信度基础

负结果的价值取决于方法是否可信：采样器是否采对分布、筛选器是否识破伪造、平衡判定是否严格、自由能差的误差是否小于结论的量级。本节汇总四轮共用的基础。

### 2.1 采样器与精确验证

状态空间为 \(N\) 个自然标记元素的偏序（关系只允许 \(i<j\)），基础测度为自然标记偏序上的均匀测度。采样核为 addable 单关系添加 / cover 关系删除：移动类型各以概率 \(1/2\) 选择，空分支自环（不重掷），Hastings 因子分别为 \(n_a(x)/L(y)\) 与 \(L(x)/n_a(y)\)。该核满足 detailed balance 且添加/删除严格互逆——这正是主论文工作中修正后的核（原闭包添加核不满足 detailed balance，相关旧动力学数字已撤回；本项目全部数字来自修正核的独立实现）。

小 \(N\) 精确枚举验证：\(N=7\) 全部 96,428 个自然标记偏序、\(N=6\) 全部 4,824 个，三组随机非零系数下，\(f\)、高度、\(N_1\)–\(N_4\)、作用量的采样矩与精确值全部一致（\(|z|\le1.32\)，batch-means 误差）。Parallel tempering 实现另在 \(N=7\) 验证：目标副本矩与精确枚举一致（\(|z|\le0.75\)），MBAR/TI/BAR 自由能差 6.098/6.101/6.101 对精确值 6.073。这验证的是**目标分布正确**；大 \(N\) 混合慢是另一回事，由平衡判定与自由能测量正面处理（§2.3、2.4），不靠假设。

### 2.2 筛选器校准与负对照

观测量面板：ordering fraction \(f\)、Myrheim–Meyer 维度 \(d_{\rm MM}\)、区间维度 \(d_{\rm int}\)（区间内部 ordering fraction 反演）、高度、Mirsky rank 宽度比例、link fraction、非局域诊断。面板距离（score）为相对校准均值的标准化 RMS \(z\) 分数。严格通过标准（四轮一致）：单快照 score\(_{d4}<1.5\) 且 \(d_{\rm MM}\in[3.3,4.7]\) 且 \(d_{\rm int}\in[3.1,4.9]\)。

校准的关键结论是**单指标可伪造、多观测量面板有效**：随机 DAG 在 \(N=64\)（\(p=0.03\)）给出 \(d_{\rm MM}=4.66\)、在 \(N=128\) 给出 3.84，看似四维，但 \(d_{\rm int}=1.37\)/\(1.94\)、高度与 link fraction 明确暴露。四维 sprinkling 校准（各轮独立采样，数字有小差异，结论不受影响）：\(N=64\) 时 \(f\approx0.09\)–\(0.10\)、\(d_{\rm MM}\approx4.0\)–\(4.1\)、\(d_{\rm int}\approx4.3\)、高度 \(\approx4.0\)–\(4.2\)、link fraction \(\approx0.76\)–\(0.77\)；\(N=128\) 时 \(f\approx0.10\)、\(d_{\rm MM}\approx4.0\)、\(d_{\rm int}\approx4.1\)、高度 \(\approx5.0\)–\(5.1\)、link fraction \(\approx0.65\)–\(0.66\)。已知局限：\(N=64\) 时 \(d_{\rm int}\) 校准标准差大（约 0.84）、非局域诊断常缺失，面板判别力弱于 \(N=128\)——第四轮 \(N=64\) 的 score 中位 1.97 须在此背景下读（§3.4）。

### 2.3 平衡判定

预先声明：双初始化（empty/chain，或条件系综的 KR/sprinkling/随机 DAG 三初始化）满足 \(|\Delta f|<0.03\) 且面板距离差 \(<0.75\) 才算平衡；PT 运行另报交换接受率与 walker 往返次数。标签往返不等于跨支转换——第二、三阶段明确区分了两者（往返存在但全程停留在同一支的运行不作平衡结论）。这一纪律的代价是大量运行被判为未平衡；收益是留下的每个"平衡"声明都可核查。

### 2.4 自由能差的测量与误差

支权重是核心量。沿系数缩放的 \(\lambda\)-PT 交换率健康（0.27–0.48）且有往返，但**不能跨支**：empty 初始化全程稀疏、chain 全程致密，低 \(\lambda\) 端均匀测度自身的支混合就慢。故 \(\Delta F=F_{\rm sparse}-F_{\rm dense}\) 改由序参量 umbrella-PT 测量：固定目标 \(c\)，梯子为 \(\mu\cdot n_{\rm related}\)（\(\mu<0\) 惩罚关系数、强制稀疏），mixed 初始化定位支界面 \(\mu^*\)，分支热力学积分

\[
\Delta F(0)=\int_{\mu^*}^{0}\big(\langle R\rangle_{\rm dense}-\langle R\rangle_{\rm sparse}\big)\,d\mu
\]

给出自由能差。支划分预先声明为稀疏支 \(f<0.25\)、致密支 \(f\ge0.25\)，并报阈值 0.15/0.20/0.30/0.35 的敏感性。诚实交代诊断：\(N=128\) 支界面交换接受率仅 0.002–0.005、mixed 运行往返 0 次（一级相变式跳变，PT 本身跨不过去），\(\Delta F\) 来自界面定位加分支积分，不是隧穿计数。误差主要来自 \(\mu^*\) 定位：\(N=128\) 时 \(\mu^*\) 的 \(\pm0.005\) 不确定对应 \(\Delta F\) 约 \(\pm25\)（第二阶段）至 \(\pm30\)（第三阶段）。相对于测得的数百量级，符号与量级判定不受影响；本文不声称 \(\Delta F\) 的精确值。

## 3. 四轮结果

### 3.1 第一轮 Pilot：定位到两个有限尺寸区域，\(N=128\) 未判定

**问了什么。** \(N=64\) 参数扫描（107 次点运行、103 个参数点：BDG2/BDG4/link-only 地标、随机方向、全负系数族等，双初始化）中，有没有平衡的流形样典型区域？

**关键数字。** 地标与随机方向全部失败：熵相是高度 \(\approx2\)、\(f\approx0.25\) 的二部型结构，BDG 作用量相是致密层状/近全序；随机方向 score \(\approx3.0\)–\(3.5\)、通过率 0。19 次运行达到平衡判定，全部点严格通过率 \(\le3\%\)。两个平衡区域被定位：

- **近四维区域**（target-aware 找到）：如 \(c=(-1.05,-0.35,-0.35,-0.35)\)，双初始化 \(f=0.137/0.136\)、\(d_{\rm MM}=3.62/3.64\)、高度 3.5、link fraction 0.83/0.85、score 1.32、通过率约 0.01。维度系统性偏低约 0.5、\(f\) 偏高约 50%——是介于三维与四维之间的区域。沿同方向放大系数 \(\times1.85\)–\(2\)，平衡立即被滞后取代，盆地紧贴一级相变式边界、很窄。
- **近三维盆地**（target-blind 信号）：\(c=(-1.0,-0.2,0.2,-0.2)\)，\(f=0.234\)、\(d_{\rm MM}=2.98\)、\(d_{\rm int}=3.08\)、link fraction 0.47，对三维校准的面板距离 0.61，是全轮最干净的平衡流形样盆地——但它是三维的。

强 link 惩罚的 empty 支能给出 \(d_{\rm MM}\approx4.49\) 的"假四维"，被 \(d_{\rm int}=1.73\) 与 chain 支 \(f=0.657\) 识破。\(N=128\) 复核（原系数与 \(\times1/2\)、\(\times3/4\) 缩放）强滞后：empty 支 \(f\approx0.13\)–\(0.20\)、chain 支 \(f\approx0.37\)–\(0.69\)，80 万步无漂移无隧穿。**没有平衡就没有典型性结论**：哪一支占主导、权重多少，未知。

**机制。** 混合时间是头号限制；同时已可见全负系数下作用量强度相对熵随 \(N\) 增长（区间数无 BDG 式抵消）。本轮判定：H1 为主、带 H3 信号，H2 不成立，H0 不能排除。

### 3.2 第二阶段 PT：稀疏支权重指数塌缩

**问了什么。** 上述两区域的稀疏支在 \(N=128\) 的平衡权重是多少？

**关键数字。**

| 方向 | \(N\) | \(\mu^*\) | \(\Delta F=F_{\rm sparse}-F_{\rm dense}\) | 稀疏支权重 | \(P_N\) |
|---|---:|---:|---:|---:|---:|
| 近四维 \(c=(-1.05,-0.35,-0.35,-0.35)\) | 64 | \(\approx+0.07\) | \(\approx-39\)（区间 \(-31\)…\(-47\)） | \(\approx1\) | 0.025 |
| 同上 | 128 | \(\approx-0.0825\) | \(\approx+420\)（区间 \(+408\)…\(+457\)） | \(\sim e^{-420}\) | \(\approx0\) |
| 近三维 \(c=(-1.0,-0.2,0.2,-0.2)\) | 64 | 无支分离（单相） | 量级 \(\lesssim\) 数 | — | d3: 0.975 |
| 同上 | 128 | \(\approx-0.125\) | \(\approx+450\)（区间 \(+391\)…\(+483\)） | \(\sim e^{-450}\) | \(\approx0\) |
| 两方向 \(c\propto1/N\)（\(N=128\) 取 \(c/2\)） | 128 | \(\approx-0.025\) | \(+55\)（近四维）/ \(+40\)（近三维） | \(\ll1\) | \(\approx0\) |

\(N=128\) 平衡典型构型是致密支（近四维方向 \(f=0.77\)、\(d_{\rm MM}=1.40\)、高度 27.9）；稀疏支的条件观测量（\(f=0.122\)、\(d_{\rm MM}=3.76\)）仍然"像"流形，但权重 \(e^{-420}\) 使其不构成典型相——这正是"条件观测量不冒充典型相"纪律的用处。近三维盆地在 \(N=64\) 是真平衡单相（双初始化 TI 356.7 vs 356.9 完全一致），\(N=128\) 同样塌缩，且稀疏支维度上漂（\(d_{\rm MM}=3.47\)），连三维样都不是了。\(c\propto1/N\) 缩放救不回来：临界缩放 \(\lambda_c(N)\) 下降快于 \(64/N\)（\(N=64\) 时 \(\lambda_c>1\)，\(N=128\) 时 \(\lambda_c<0.5\)）。\(\Delta F\) 每元素从 \(-0.6\) 变为 \(+3.3\)。

**机制。** 全负系数惩罚稀疏支的区间总数（\(\sim N^2\)），致密支区间数 \(\sim N\) 逃逸惩罚；\(N\) 越大账算得越输。这不是采样没混好，是自由能真的翻转。判定更新：H1/H3 仅有限尺寸成立，H2 不成立，H0 对常数 \(c\) 与 \(c\propto1/N\) 显著加强。

### 3.3 第三阶段 BDG 抵消型族：避开 \(N^2\) 惩罚，输给熵与致密支

**问了什么。** 第二阶段的塌缩机制来自无抵消。BDG 式正负交替系数在匹配维度 sprinkling 上使 \(S=O(N)\)（BDG4 在 d=4 上 \(S/N\approx-0.44\)，\(N=64\)…\(512\) 近常数）。换抵消型族，流形相是否存在？

**理论预判（扫描前由 sprinkling/对照系综实测）。** 抵消是真的、但只对匹配维度；KR/layered 被 \(-0.125\beta N^2\)（BDG4）惩罚，但熵相的熵也是 \(O(N^2)\)（熵密度量级 0.1–0.17），压过它需 \(\beta=O(1)\)；chain 的 \(S/N\approx0\)，在 \(O(N)\) 上以约 \(0.44\beta N\) 压过流形支；BDG4 甚至偏爱 d=3（\(S/N\approx+0.5\)–\(1.0\)，高于 d=4 的 \(-0.44\)）。为给抵消型族最强机会，另用线性规划设计方向 LP1 \(=(-1,\,12.01,\,-25,\,13.51)\)：约束符号交替、对 d=4 比例向量矩抵消 \(c\cdot v_4=0\)、压制全部非 d4 对照系综，纸面上把流形–chain 的 \(S/N\) 差由 \(-0.46\) 翻为约 \(+0.45\)。

**关键数字。** \(N=64\) 扫 74 个参数点（BDG2 \(\beta=0.01\)–\(0.60\)、BDG4 \(\beta=0.003\)–\(0.20\)、BDG 系数 \(\pm20\)–\(30\%\) 扰动、交替几何族 \(c=(-a,ar,-ar^2,ar^3)\) \(r=1\)–\(4\)、LP 设计方向及插值），双初始化，**严格通过率全部为 0**；仅 3 点平衡且都是熵相变形结构（\(f\approx0.3\)、\(d_{\rm MM}\approx2.7\)），最佳 score\(_{d4}\approx2.82\)（通过线 1.5；对比第一轮全负族最佳平衡点 1.32）。所有方向 empty 支 \(f\) 随耦合单调上升 0.25→0.38，从不向流形样 \(f\approx0.1\) 移动——正 \(c_2\) 奖励 \(N_2\)，把典型构型推密。target-aware（LP）与 target-blind 两条线都没有流形盆地，连三维的也没有。

\(N=128\) 代表点 \(\mu\)-umbrella 测量（界面交换率 0.004–0.005、mixed 往返 0、误差 \(\pm30\) 量级）：BDG4 \(\beta=0.04\) 的 \(\Delta F\approx+290\)，LP1 \(\beta=0.04\) 的 \(\Delta F\approx+429\)，BDG2 扰动平衡点 \(\Delta F\approx+73\)…\(+165\)（阈值依赖）；\(P_{128}=0\)。更关键的是**稀疏支本身非流形**（\(f\approx0.24\)、\(d_{\rm MM}\approx2.9\)、score\(_{d4}\approx2.9\)），且 \(\mu\) 强惩罚到 \(-0.30\) 时 \(f<0.15\) 占比仍恒为 0。

**机制。** 弱耦合熵相赢，强耦合致密支赢，中间没有流形窗口；流形样构型在这个族里连亚稳支都不构成，不只是权重输。两种失败机制不同：全负族输在 \(N^2\) 惩罚，抵消型族输在两面夹击。判定：H2 第三次不成立，H1/H3 不新增，H0 覆盖面扩大到抵消型族。

### 3.4 第四阶段条件系综：根源在构型计数

**问了什么。** 前三轮问"动力学自己选不选流形"。本轮问更基础的：把 \(f\) 强行钉在四维 sprinkling 值 \(\approx0.09\)、其余完全自由（均匀测度），条件典型构型是什么？判定标准在正式运行前预注册。两种实现互校：\(\mu\)-umbrella PT + MBAR 重加权（ESS 仅 3–23，低于预声明门槛，只作校验）与硬窗口约束采样（主结果，目标恰为窗口均匀分布，detailed balance 保持）；KR/sprinkling/随机 DAG 三初始化收敛到不可区分的分布（score 中位差 \(\le0.09\)）。

**关键数字。** 钉住 \(f\) 本身需要 \(\mu^*\approx-1.48\)（\(N=64\)）、\(-1.49\)（\(N=128\)）的 \(O(1)\) 关系惩罚耦合，不随 \(N\) 衰减；均匀系综下 \(f\approx0.09\) 的概率为 \(e^{-O(N^2)}\)（\(-\ln P\) 粗估 \(\approx225\)（\(N=64\)）、\(\approx850\pm50\)（\(N=128\)），每对元素约 0.10–0.11）。条件典型构型（硬窗口 \(f\in[0.08,0.10]\)，微窗口几乎相同）：

| \(N\) | 高度（校准 d4） | link fraction（校准） | \(d_{\rm int}\) | score\(_{d4}\) 中位 | 严格通过 |
|---:|---:|---:|---|---:|---:|
| 64 | \(2.59\pm0.49\)（4.2） | 0.990（0.757） | 无定义（0% 快照有限） | 1.97 | 0 |
| 128 | \(\approx2.0\)（5.1） | 1.000（0.651） | 无定义（0% 快照有限） | 3.8 | 0 |

合计 9600 快照无一严格通过；\(d_{\rm MM}\approx4.0\) 是被 \(f\) 钉住伪造的，高度/link fraction/宽度（\(\approx0.51\) vs 校准 0.358）/区间结构全部暴露其为 KR 二部结构，与同 \(f\) 的 KR 对照几乎重合（\(N=128\) score 3.8 vs 3.79）。趋势随 \(N\) **漂走**：score 中位 1.97→3.8。连从真四维 sprinkling 出发也会在 burn-in 内塌回 KR——流形样构型在同 \(f\) 构型空间里连亚稳盆地都不构成。事前主观估计（条件典型构型流形样概率 15%–25%）落空，如实记录。

**机制。** 只钉 \(f\) 的机制基本关闭；问题不在动力学没找对，而在自然标记计数本身不站在流形一边：同 \(f\) 下熵型构型指数压倒流形样构型。任何作用量要在同 \(f\) 构型间分辨出流形并压过 \(O(N^2)\) 熵差——区间丰度线性组合前三轮已基本排除能做到这一点。

## 4. 综合判定

| 假设 | 最终状态 | 依据 |
|---|---|---|
| **H0** 无稳定流形相 | **显著加强**（在已探索范围内） | 全负族（常数 \(c\) 与 \(c\propto1/N\)）、BDG 方向及 \(\pm30\%\) 扰动、交替几何族、LP 矩抵消设计方向，\(N=128\) 稀疏支 \(\Delta F\) 均为正数百量级或通过率为 0；条件系综显示根源在计数 |
| **H1** 有限尺寸候选盆地 | **成立，已定性** | \(N=64\) 近四维平衡区域（score 1.32）真实存在，但 \(\Delta F\) 从 \(-39\) 翻转为 \(+420\)，是有限尺寸效应而非连续统相先兆 |
| **H2** 候选四维流形相 | **不成立** | 四轮无任何平衡典型构型通过严格筛选并随 \(N\) 保持；\(P_{128}\approx0\) 处处成立 |
| **H3** 非四维稳定相 | **降级为有限尺寸现象** | 近三维盆地 \(N=64\) 平衡且干净（面板距离 0.61），\(N=128\) 权重 \(\sim e^{-450}\)；抵消型族连三维盆地都不新增 |

一句话综合判定：**在自然标记测度、欧氏化平衡系综与 \(N_1\)…\(N_4\) 线性作用量的已探索子空间内，四维（及三维）流形样构型不是、也不接近成为稳定典型相；其平衡权重随 \(N\) 指数塌缩，且同 ordering fraction 下的构型计数本身由 KR 熵结构主导。**

四轮关键数字汇总：

| 轮次 | 核心量 | \(N=64\) | \(N=128\) |
|---|---|---|---|
| 1 Pilot | 最佳平衡 score / 通过率 | 1.32 / \(\le0.03\) | 未平衡（滞后） |
| 2 PT（近四维） | \(\Delta F\) / \(P_N\) | \(-39\) / 0.025 | \(+420\) / \(\approx0\) |
| 2 PT（近三维） | \(\Delta F\) / \(P_N\)(d3) | 单相 / 0.975 | \(+450\) / \(\approx0\) |
| 2 PT（\(c\propto1/N\)） | \(\Delta F\) | — | \(+55\) / \(+40\) |
| 3 BDG 抵消型 | 通过率；\(\Delta F\) | 74 点全 0 | \(+290\)（BDG4）/ \(+429\)（LP1） |
| 4 条件系综 \(f\approx0.09\) | score 中位 / 通过 | 1.97 / 0 | 3.8 / 0（合计 0/9600） |

## 5. 这个负结果排除了什么、没有排除什么

**已排除**（自然标记测度、欧氏化系综、\(N\le128\) 内）：

- 全负系数族（含近四维、近三维方向）常数 \(c\) 与 \(c\propto1/N\) 两种缩放下的稳定流形相；
- BDG2 方向 \(\beta\in[0.01,0.60]\)、BDG4 方向 \(\beta\in[0.003,0.20]\)、BDG 系数 \(\pm30\%\) 符号保持扰动邻域、交替几何族 \(r\in[1,4]\)、矩抵消加竞争压制的 LP 设计方向 \(\beta\in[0.01,0.15]\) 及 BDG4–LP1 插值；
- "只钉住 \(f\)"型机制（关系数化学势、\(f\) 约束）：钉对 \(f\) 得到的是 KR 结构；
- 以单维度估计器（\(d_{\rm MM}\)）为据的四维宣称方式：随机 DAG 与同 \(f\) 的 KR 结构都能伪造。

**未排除**（逐条说明为什么）：

1. **\(\beta=O(1)\) 强耦合角。** 理论粗估熵相在 BDG4 \(\beta\gtrsim1\)（BDG2 \(\beta\gtrsim0.7\)）被压过，但该区单链接受率已崩塌（\(\beta=0.2\) 时 0.27/0.00），平衡判定需要 PT 专门测量，本项目未做。预判是 chain 的 \(O(N)\) 优势接管、结果为负，但这是预判不是测量——采样不可达不等于已排除。
2. **含 \(N_{5+}\) 的长区间项或非区间作用量。** 本项目作用量只含 \(N_1\)…\(N_4\) 线性组合。长区间项改变竞争格局的可能性未测；非区间项（如显式高度/宽度惩罚）在概念上向"加结构"靠拢，与纯区间丰度动力学的解释等级不同。
3. **无标记测度。** 全部结果在自然标记测度下。KR 熵优势有很大一块来自标记计数；无标记同构类测度直接改变构型权重，是唯一直接抽掉熵相地基的杠杆，第四轮结果反而提升其相对重要性。未排除的原因是实现成本（自同构群重加权）与量级未知：要翻的是每对元素约 0.1 的熵差，重加权因子是否够大需先估算。
4. **CDT 式分层限制。** 强行加全局分层结构（固定层宽剖面等）在相邻领域（因果动力学三角剖分）被证明能长出四维时空；本项目未测。第四轮"自由构型空间不产生流形"恰是加结构的理由。代价是把一部分答案塞进规则，解释力打折。
5. **生长动力学。** 逐个加元素的生长规则（sequential growth、transitive percolation 类）的典型产物可以不同于平衡典型构型；本项目只测平衡系综。生长规则需要有 \(O(N^2)\) 量级的选择效应才能对抗第四轮测得的计数压制，未测。
6. **洛伦兹量子求和。** 权重 \(e^{iS}\) 靠干涉相消压制熵相，概念上最正统；数值符号问题使本项目完全够不着。欧氏化结论不外推至此。
7. **更强的系数缩放 \(c(N)\)。** 只测了常数与 \(c\propto1/N\)；临界缩放 \(\lambda_c(N)\) 的完整标度未测（已知下降快于 \(64/N\)）。若 \(\lambda_c\to0\) 快于任何幂律，该族内筛选路线关闭；本项目未判定这一点。
8. **\(N>128\) 的新现象。** 全部趋势（\(\Delta F\) 符号、score 漂移）随 \(N\) 远离流形，故 \(N=256\) 在找到候选前不值得跑；但严格说大 \(N\) 未测，结论的 \(N\) 范围是 \(N\le128\) 加趋势外推。

主观概率更新（估计，非统计，记录备查）：CDT 分层 40%–50%、无标记测度 20%–30%、生长动力学 10%–20%、\(N_{5+}\) 作用量下调；再在自然标记平衡系综里筛作用量，预期收益已很低。项目按 aily 决定在此收尾。

## 6. 对主论文的意义

主论文（"Target-Blind Continuum Emergence in Causal Set Quantum Gravity"，EPJ Plus 在审，EPJP-D-26-09505）提出 target-blind 协议：发现阶段不预设 \(d=4\)、不以 Einstein 方程筛选，校准与负对照先行，discovery/留出/稳健性观测量分工，嵌入只作事后验证，并以存活系综比例 \(f_{\rm cont}(N)\)（强结果为 \(f_{\rm cont}(N)\to f_*>0\)）刻画连续统涌现。本项目是该协议的一次实际执行，教训有三：

1. **\(f_{\rm cont}\) 式的量必须测权重，不能看条件观测量。** 第一轮的稀疏支条件观测量在 \(N=128\) 仍"像"流形（\(d_{\rm MM}=3.76\)），若只报条件平均会得出错误乐观结论；自由能差 \(\Delta F\approx+420\) 表明其权重 \(e^{-420}\)。协议中"存活比例"的操作化必须包含支权重测量（umbrella/PT 类方法），占有率平均在滞后存在时无意义。
2. **平衡判定与支界面诊断是协议的承重墙。** \(\lambda\)-PT 有往返却不跨支、界面交换率 0.002–0.005——"PT 跑了"不等于"平衡了"。协议的候选保留规则在 \(N=256\) 的正式执行（修正核下尚未完成）应预注册同等严格的平衡标准：双初始化一致性、界面交换率、往返与跨支的区分。
3. **负结果与协议的预期一致且强化其必要性。** 协议本就把"无稳定流形相"列为可证伪的可能结局；本项目在作用量族层面给出了该结局的机制级证据（\(N^2\) 惩罚、熵–致密夹击、计数主导），并标明未排除的出口（测度、结构、生长、洛伦兹）各自需要什么新成分。这使主论文讨论中"链条断在第一环"的定位更具体：断点不在筛选器或采样器正确性，而在构型计数与测度选择。

同时注意边界：本项目结论不改变主论文已提交版本的内容，也不构成对因果集纲领本身的否定——它排除的是一个具体的动力学实现角落（自然标记、欧氏化、\(N_1\)…\(N_4\) 线性作用量），而纲领的其他实现（无标记测度、生长动力学、洛伦兹求和）正是未排除清单的主体。

## 7. 数据与代码位置索引

全部材料原在内部工作目录（historical internal path）下，现公开于本仓库 scripts/、summary/、reports/；采样与分析代码为本项目独立实现，未使用任何克隆仓库内容；未改主论文与游戏，未提交/推送，未联系任何人。

| 材料 | 位置 |
|---|---|
| 研究方案 | `files/causal-set-screening-dynamics-research-proposal-2026-12-24.md` |
| 第一轮 pilot 报告 | `files/causal-set-screening-pilot-report-2026-12-24.md` |
| 第二阶段 PT 报告 | `files/causal-set-screening-pt-report-2026-12-24.md` |
| 第三阶段 BDG 抵消型报告 | `files/causal-set-screening-bdg-report-2026-12-24.md` |
| 第四阶段条件系综报告 | `files/causal-set-screening-conditional-report-2026-12-24.md` |
| 本综合报告 | `files/causal-set-screening-negative-result-2026-12-24.md` |
| 第一轮代码/数据（约 55 MB） | `<historical internal path>/hidden_files/screening-pilot-2026-12-24/`（`screen_sampler.c`、`pilot.py`、`data/`） |
| 第二阶段代码/数据（约 6 MB） | `<historical internal path>/hidden_files/screening-pilot-2026-12-24/pt-stage2/`（`pt_sampler.c`、`analyze_pt.py`、`analyze_mu.py`） |
| 第三阶段代码/数据（约 30 MB） | `<historical internal path>/hidden_files/screening-pilot-2026-12-24/bdg-stage3/`（`theory.py`、`lp_design.py`、`scan3.py`、`analyze_mu3.py`） |
| 第四阶段代码/数据（约 190 MB） | `<historical internal path>/hidden_files/screening-pilot-2026-12-24/conditional-stage4/`（`PREREGISTERED_CRITERIA.md`、`pt_sampler_cond.c`、`analyze_cond.py`） |

数字一致性说明：各轮校准集为独立采样，四维 sprinkling 校准量在轮间有小差异（如 \(N=128\) 高度 5.0 vs 5.1、link fraction 0.660 vs 0.651），本文引用时保留各轮原值；BDG4 在 d=4 上的 \(S/N\approx-0.44\)（\(N\) 扫描均值）与 LP 对比中的 \(-0.46\)（\(N=128\) 估算）为同一量的不同估计。所有差异远小于结论量级，不影响判定。

---

**总评：** aily 的筛选思路把问题问到了底。四轮下来，筛选动力学能定位流形样区域（第一轮）、能测出其有限尺寸本质（第二阶段）、能排除抵消型族（第三阶段），最终定位到根源——构型计数本身（第四阶段）。这不是"动力学没找对"，而是"在这个测度与系综里，构型空间不站在流形一边"。负结果至此完整、自洽、可引用；未排除的出口已逐条标明，留待将来决定是否重开。

---

**2026-12-24 晚间纠错（BDG 相图轮发现）**：μ-umbrella 占用率定位 μ* 的方法被证伪——短跑/长跑/第三阶段三组 ΔF 互相矛盾（BDG4 β=0.04, N=128：+32 / −17 / +290，符号不稳），界面被初始化奇偶钉住。因此本文及第二、三阶段报告中所有 μ-umbrella ΔF 数值（+420、+450、+290、+429 等）应降级为定性指示，不应再作为定量数值引用。定性结论（稀疏/流形样支权重随 N 塌缩、致密支强势）仍有双初始化滞后、支结构、Δ⟨S⟩ 与 N² 惩罚机制支持；严格通过率全零、条件系综 KR 结构等不依赖 ΔF 的结论不受影响。详见 BDG 相图报告 §4。
