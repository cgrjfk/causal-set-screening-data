# 因果集筛选动力学第二阶段：Parallel Tempering 测自由能差与 P_N 标度

> ⚠️ **更正警告 / CORRECTION — μ-umbrella ΔF 数值已撤回，请勿定量引用。**
> 本报告中的 μ-umbrella 占据率法自由能差 \(\Delta F\) 数值已被后续运行证伪：同一参数下短跑/长跑给出符号不稳定的结果（界面被初始化奇偶钉住、不迁移）。这些数值仅保留作审计轨迹，**只能作定性指示，不可定量引用**。定性结论（无稳定流形相、稀疏支权重随 \(N\) 塌缩）不依赖这些数值，依据是：双初始化滞回、亚稳分支结构、严格筛选通过率为零、条件系综典型构型为 KR 熵结构、以及 \(N^2\) 惩罚/熵—致密夹击机制。详见综合报告文末更正注与论文 §6。
> **EN:** The μ-umbrella \(\Delta F\) values in this report are **superseded**: the occupancy method was falsified by later runs (sign instability at fixed parameters; the interface is pinned by initialization parity). They are retained only as an audit trail and **must not be cited quantitatively** — qualitative indication only. The qualitative conclusions rest on hysteresis, metastable-branch structure, zero strict pass rates, the KR conditional-ensemble structure, and the \(N^2\)-penalty / entropy–dense-pincer mechanisms. See the correction note in the synthesis report and §6 of the manuscript.

## Parallel Tempering and Branch Weights (Stage 2)

## English Abstract

Parallel-tempering and umbrella runs indicate that the sparse manifoldlike branch loses equilibrium weight as $N$ grows from 64 to 128, for both the near-4D and near-3D directions. Note: the quantitative $\Delta F$ values in this report were later superseded (see the correction note in the synthesis report); only the qualitative collapse conclusion stands. (Report body in Chinese.)

**日期：** 2026-12-24
**想法来源：** aily；**执行：** Nyx
**状态：** 第二阶段完成。**核心结果：稀疏流形样支的权重随 N 塌缩。** N=64 时稀疏支自由能低于致密支约 39（近四维方向）；N=128 时稀疏支自由能高于致密支约 420（近四维）/约 450（近三维），平衡典型构型是致密层状结构，严格筛选通过率 \(P_N\approx0\)。系数按 \(c\propto1/N\) 缩放（N=128 取 c/2）仍不够，致密支仍以 \(\Delta F\approx+40\)–\(55\) 占优。

数据/脚本：`<historical internal path>/hidden_files/screening-pilot-2026-12-24/pt-stage2/`（`pt_sampler.c`、`analyze_pt.py`、`analyze_mu.py`、`run_formal.sh`、`run_mu.sh`、`run_mu2.sh`、`data/` 约 6 MB）。未使用克隆仓库 `repo/` 的任何内容；未改主论文/游戏，未提交/推送/联系任何人。

---

## 1. 一句话结论

第一轮在 N=64 找到的近四维平衡区域和近三维盆地，**都是有限尺寸效应**：常数系数下，N 从 64 到 128，稀疏支相对致密支的自由能差 \(\Delta F=F_{\rm sparse}-F_{\rm dense}\) 从约 \(-39\)（稀疏占优）翻转为约 \(+420\)（致密占优），稀疏支平衡权重从 \(\approx1\) 塌缩到 \(\sim e^{-420}\)。\(P_N\)（严格筛选通过率）随之从 N=64 的 0.025（近四维）/0.975（近三维对 d3 校准）塌缩到 N=128 的 \(\approx0\)。判定更新为：**H1/H3 仅作为有限尺寸现象成立；对常数 c 与 \(c\propto1/N\) 两种缩放，H0（无稳定流形相）被显著加强；H2 仍不成立。**

## 2. 方法

### 2.1 PT 实现与验证

- 副本权重 \(\exp(\lambda_r S_{\rm unit}(x)+\mu_r n_{\rm related}(x))\)，\(S_{\rm unit}=\sum_k c_kN_k\) 为目标系数作用量。副本内为第一轮已验证的 addable/remove-cover MH 核（Hastings 因子同前）；相邻副本交换接受率 \(\min(1,\exp[(\lambda_i-\lambda_j)(S_j-S_i)+(\mu_i-\mu_j)(R_j-R_i)])\)，满足乘积测度 detailed balance。Walker 标签随构型移动，往返（round trip）= 标签先后到达梯子两端。
- 小 N 精确验证（N=7，96,428 状态，目标副本矩 vs 精确枚举）：
  - λ 梯子（0→1，8 副本，近四维 c）：f 采样 0.2286±0.0078 vs 精确 0.2276（z=0.13）；作用量 z=-0.01；交换接受率 0.82–0.88，往返 99 次。
  - μ 梯子（λ=1，μ=-0.7→0，chain 初始化）：f z=-0.41，作用量 z=0.09，高度 z=-0.75；往返 215 次。
  - MBAR/TI 自由能差（N=7，λ 0→1）：MBAR 6.098、TI 6.101、BAR 6.101，精确值 6.073。
- 支划分预先声明：稀疏支 f<0.25，致密支 f≥0.25；阈值敏感性 0.20/0.30/0.35 一并报告（见 §3.3）。

### 2.2 两条梯子：λ-PT 与 μ-umbrella PT

先沿系数缩放 λ·c 做 PT（N=64：16 副本 λ=0→1；N=128：24 副本；双初始化 empty/chain；每副本 40 万–100 万步）。结果发现 **λ-PT 不能跨支**：交换接受率健康（N=64 近四维 empty 0.40–0.48、往返 68 次；N=128 empty 0.27–0.41、往返 6 次），但 empty 初始化全程停留在稀疏支、chain 初始化停留在致密支——标签往返不等于支转换，低 λ 端均匀测度的支混合本身就慢。λ-PT 的 TI/MBAR 自由能因此是**分支限制**的：如近四维 N=128，empty 支 TI \(\Delta F(\lambda:0\to1)=1451.5\)，chain 支（部分数据，运行被服务重启中断）1298.0，两者差约 154 只是支间差的一部分（λ=0 处支权重差未计）。

因此改用序参量 umbrella-PT：固定目标 c，梯子为 \(\mu\cdot n_{\rm related}\)（μ 负值惩罚关系数、强制稀疏）。μ 扫描（双初始化 + mixed 初始化）给出：

- 两支的分支限制观测量 \(\langle R\rangle_{\rm sparse}(\mu)\)、\(\langle R\rangle_{\rm dense}(\mu)\)（empty/chain 初始化分别停留在各支，滞后环完整可见）；
- mixed 初始化下支界面位置 \(\mu^*\)（稀疏/致密副本的分界，界面交换接受率在 N=128 只有 0.002–0.004、往返 0 次——一级相变式跳变，PT 本身跨不过去，如实报告）；
- 分支自由能差由热力学积分 \(\Delta F(0)=\int_{\mu^*}^{0}(\langle R\rangle_{\rm dense}-\langle R\rangle_{\rm sparse})\,d\mu\) 得到。误差主要来自 \(\mu^*\) 定位：\(d\Delta F\approx(\langle R\rangle_{\rm de}-\langle R\rangle_{\rm sp})\,d\mu^*\)，N=128 时 \(\langle R\rangle\) 差约 4900，\(\mu^*\) ±0.005 对应 \(\Delta F\) ±25。相对 \(\Delta F\) 本身（数百）足够判定符号与量级。

## 3. 结果

### 3.1 近四维方向 c=(-1.05,-0.35,-0.35,-0.35)

| N | \(\mu^*\) | \(\Delta F=F_{\rm sp}-F_{\rm de}\)（μ=0） | 稀疏支权重 | 目标副本平衡典型构型 | \(P_N\)（d4 严格） |
|---|---|---|---|---|---|
| 64 | ≈+0.07 | ≈-39（μ*∈[0.06,0.08] 时 -31…-47） | \(\approx1\) | f=0.134，d_MM=3.65，高度 3.6，link frac 0.85 | 0.025 |
| 128 | ≈-0.0825 | ≈+420（μ*∈[-0.09,-0.08] 时 +408…+457） | \(\sim e^{-420}\) | 致密支 f=0.77，d_MM=1.40，高度 27.9，link frac 0.06 | \(\approx0\) |

- N=64 mixed μ-PT：稀疏支平衡到 μ=0.03，μ=0.05–0.07 出现翻转，μ=0.08 致密占优，界面 \(\mu^*\approx0.07\)；交换率 0.67–0.92（界面 0.19），往返 208 次。λ-PT empty 目标副本 f=0.134、\(P_N=0.025\)，与第一轮一致；chain 初始化 λ-PT 目标稀疏占有率 0.44、TI 与 empty 差 10.5——该运行未平衡（dense 构型被交换持续注入），不作平衡结论，仅作滞后记录。
- N=128 mixed μ-PT（μ=-0.13…-0.04，步长 0.005）：μ≤-0.085 全稀疏（f≈0.116），μ≥-0.080 全致密（f≈0.64），界面交换接受率 0.004，往返 0。稀疏支条件观测量（empty 初始化）f=0.122、d_MM=3.76，但其平衡权重 \(\sim e^{-420}\)，不构成典型相。

### 3.2 近三维方向 c=(-1.0,-0.2,0.2,-0.2)

| N | \(\mu^*\) | \(\Delta F\)（μ=0） | 稀疏支权重 | 目标副本平衡典型构型 | \(P_N\) |
|---|---|---|---|---|---|
| 64 | 无支分离（单相 crossover） | 阈值依赖，量级 \(\lesssim\) 数 | — | f=0.234，d_MM=2.98，d_int=3.05，高度 5.4，link frac 0.47 | d3: 0.975；d4: 0 |
| 128 | ≈-0.125 | ≈+450（μ*∈[-0.14,-0.11] 时 +391…+483） | \(\sim e^{-450}\) | 致密支 f=0.64，d_MM=1.66，高度 15.7，link frac 0.09 | \(\approx0\) |

- N=64 双初始化 λ-PT 完全一致（TI 356.7 vs 356.9，目标 f/d_MM 相同，往返 9/10 次）：近三维盆地在 N=64 是真平衡单相，μ 扫描无滞后。所谓“支权重”在此只是 f 阈值切分单峰分布（thr=0.25 时 p_sparse≈0.80），不具相分离含义。
- N=128 同样塌缩：稀疏支条件观测量 f=0.156、d_MM=3.47（已不是三维样，维度随 N 上漂），权重 \(\sim e^{-450}\)。**近三维盆地也不是稳定相。**

### 3.3 阈值敏感性与缩放 c∝1/N

- 阈值 0.20/0.25/0.30/0.35 下，N=64 近四维 \(\Delta F\) 为 -36…-37（同一 μ* 估计下）；N=128 两方向支间 f 间隔巨大（0.12 vs 0.64–0.77），阈值选择不影响结论。
- 系数缩放 \(c\propto1/N\)（N=128 取 c/2，mixed μ-PT）：两方向界面 \(\mu^*\approx-0.025\)，\(\Delta F(0)\approx+55\)（近四维）/+40（近三维），目标副本仍为致密支（f=0.46/0.38，d_MM=2.11/2.37），\(P_N\approx0\)。**1/N 缩放不足以保住稀疏支**；临界缩放 \(\lambda_c(N)\) 随 N 下降快于 64/N（N=64 时 \(\lambda_c>1\)，N=128 时 \(\lambda_c<0.5\)）。

### 3.4 平衡诊断汇总（诚实版）

- 交换接受率：λ-PT 0.27–0.48（N=64/128 empty），μ-PT 同支内 0.63–0.92，**支界面处 0.002–0.004**。
- 往返：N=64 μ-PT mixed 208 次（真往返）；N=128 mixed μ-PT 0 次——界面不可跨，\(\Delta F\) 来自支 TI 积分 + 界面定位，不是来自支间隧穿计数。
- 双初始化一致性：近三维 N=64 完全一致；其余组合双初始化停留在不同支（滞后），平衡判定来自 \(\mu^*\) 相对 0 的位置与 \(\Delta F\) 符号，不来自占有率平均。
- 一次服务重启中断了 λ-PT 的 N=128 chain 运行（部分数据保留，TI 仅作参考）；不影响 μ-PT 结论。

## 4. 判定更新

- **H2（候选四维流形相）：不成立**（同第一轮，且更强）。
- **H1（有限尺寸近四维候选）：成立但已定性**——它是 N=64 的有限尺寸平衡区域，权重随 N 指数塌缩（\(\Delta F\) 每元素从 -0.6 变为 +3.3），不是连续统相的先兆。
- **H3（非四维稳定相）：降级**——近三维盆地同样只在 N=64 平衡，N=128 权重 \(\sim e^{-450}\)。
- **H0（无稳定流形相）：显著加强**——对常数 c 与 \(c\propto1/N\) 两种缩放、两个方向，稀疏流形样支在 N=128 的平衡权重都可忽略。未排除的是：更强的系数缩放 \(c(N)\)（如 \(\lambda_c(N)\) 标度本身）、其他作用量方向、无标记测度——这些是新问题，不是本 pilot 的结论。
- target-aware/target-blind 区分不变：近四维区域是 target-aware 定位的；其塌缩结论与定位方式无关。欧氏化、自然标记测度下的结论不外推到洛伦兹动力学。

## 5. 下一步（按性价比排序）

1. **测 \(\lambda_c(N)\) 标度**：在 N=32/48/64/96/128 定位支界面 \(\mu^*(\lambda)\) 或临界耦合，判断是否存在使稀疏支存活的 \(c(N)\) 标度律；若 \(\lambda_c\to0\) 快于任何幂律，筛选路线在此作用量族内关闭。
2. 若要 \(\Delta F\) 的精确值（而非 ±25 量级），用以 R 为序参量的 Wang–Landau 测态密度比；对当前判定（符号与数百量级）非必需。
3. 换作用量族（如含 N5+、或 BDG 式抵消结构使作用量强度不随 N² 增长）再筛——本族塌缩的机制是稀疏支 \(N_k\) 总量 \(\sim N^2\) 被全负系数惩罚、致密支 \(N_k\sim N\) 逃逸惩罚，抵消型作用量可能避开这一机制。
4. N=256 只在找到存活标度后才值得跑。

**总评：** PT 把第一轮的“未判定”变成了判定——稀疏流形样支在 N=64 是真平衡、在 N=128 权重塌缩到 \(e^{-420}\) 量级。aily 的筛选思路成功定位了流形样区域并测出了它的有限尺寸本质；在这个作用量族里，四维（和三维）都不是热力学相。下一步的问题从“有没有盆地”变成“有没有标度律能保住它”。
