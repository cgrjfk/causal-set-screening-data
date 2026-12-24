# Benchmarking Causal Set Dimension Estimators + Adding Spectral Dimension to the Panel

**Date:** 2026-12-24
**Idea source:** aily; **execution:** Nyx
**Status:** Complete. **Core result: naive spectral dimension (random walk on the link graph) fails calibration on causal sets — no plateau, and its peak is non-monotonic in dimension; as a discriminating feature it can add a little true-positive rate to the old panel, but it does not constitute a dimension estimator. The most fake-resistant single estimators are the interval dimension \(d_{\rm int}\) and height/link fraction; the old panel already exposes hard fake 4D at a rate of 100% (AUC=1.0), and the recommended minimal panel is \(d_{\rm int}\) + height + link fraction.**

Data/scripts: `<historical internal path>/hidden_files/dimension-estimators-2026-12-24/` (`estimators.py`, `benchmark.py`, `data/benchmark_results.json`). Nothing from the cloned repository `repo/` was used; the main paper/game were not changed, and nothing was submitted/pushed and no one was contacted.

---

## English Abstract

**Benchmarking dimension estimators for causal sets, with a spectral-dimension test.** We compare Myrheim–Meyer dimension \(d_{\rm MM}\), interval dimension \(d_{\rm int}\), midpoint-scaling dimension \(d_{\rm mid}\), height scaling, naive spectral dimension \(d_s\) from random walks on the undirected link graph, and the existing multi-observable panel score, at \(N=128\) (48 samples per ensemble; thresholds set on a calibration half of \(d=4\) sprinklings, evaluated on the held-out half and on fake ensembles). The naive spectral dimension fails calibration: \(d_s(t)\) has no plateau at the sprinkling dimension for \(d=2,3,4,5\) at \(N=128\)–\(512\); its peak is non-monotonic in \(d\) (highest at \(d=3\)) and the return probability saturates within a few steps because the link graph is small-world/expander-like with mean degree growing in \(N\). As a discriminating feature, however, the peak height \(d_s^{\rm peak}\) is useful: adding it to the old panel raises held-out true-positive rate from 0.96 to 1.00 at zero hard-fake false positives. Single-estimator results against hard fakes (random DAG tuned to \(f\approx0.10\), KR bipartite at \(f\approx0.09\), conditional-ensemble snapshots): \(d_{\rm MM}\) is fooled (AUC 0.36, false-positive rate 0.91), while \(d_{\rm int}\), height, and link fraction each achieve AUC 1.00 and FPR 0. The old panel already achieves AUC 1.00 / FPR 0 on hard fakes; the recommended minimal panel is \(d_{\rm int}\) + height + link fraction (AUC 1.00, TPR 1.00). Midpoint dimension is a strong independent estimator (AUC 0.999) but undefined exactly on KR-like structures. Height scaling underestimates dimension badly at accessible \(N\) (\(d_{\rm height}=3.13\) for true \(d=4\)). For the target-blind protocol we recommend: never certify dimension by \(d_{\rm MM}\) alone; require at least one interval-internal estimator plus one global-shape observable; treat undefined \(d_{\rm int}\) as rejection, not missing data; and do not use naive link-graph spectral dimension as a dimension estimator in causal sets.

---

## 1. Problem and methodological discipline

The lesson of the four screening rounds is that single observables can be faked while a multi-observable panel works. This report quantifies that: how fake-resistant each estimator is on its own, how much adding spectral dimension to the panel improves the exposure rate, and what the minimal sufficient panel is.

**Estimator definitions.**

- \(d_{\rm MM}\): inversion of the Myrheim–Meyer formula \(f(d)=\Gamma(d+1)\Gamma(d/2)/(2\Gamma(3d/2))\) from the ordering fraction \(f\).
- \(d_{\rm int}\): the ordering fractions inside intervals with at least \(\max(4,N/16)\) interior elements are aggregated and inverted the same way (following the pilot definition); undefined when there are not enough large intervals.
- \(d_{\rm mid}\): the midpoint ratio of the largest interval, \(r=\max_k\min(|I(i,k)|,|I(k,j)|)/|I(i,j)|\), with \(d_{\rm mid}=-\log_2 r\) (on sprinklings \(r\approx2^{-d}\) in order of magnitude; calibration in §3).
- Height scaling: ensemble-level fit \(\langle h\rangle\sim N^{1/d}\); single-sample height as a panel feature.
- Spectral dimension \(d_s(t)=-2\,d\ln P(t)/d\ln t\), where \(P(t)\) is the mean return probability of a lazy random walk on the undirected graph, computed exactly by spectral methods (eigenvalues of the normalized adjacency matrix, \(P(t)=\frac1N\sum_i((1+\lambda_i)/2)^t\), with an isolated-vertex correction). The main choice is the link (cover) graph — it is the graph closest to "local connections"; the relation graph serves as a sensitivity comparison (denser, saturating faster, \(d_s\) plateau value \(\approx0.01\)–\(0.05\), worse across the board; only the link graph is reported below). Features: plateau median \(d_s^{\rm plateau}\) (\(t\in[4,40]\)), peak \(d_s^{\rm peak}\) (maximum over \(t\in[2,40]\)), and peak position.
- Old panel score: the standardized RMS \(z\) of \(d_{\rm MM},d_{\rm int},\) height, link fraction, width fraction, nonlocal relative to the d4 calibration (following the pilot's SD floor).

**Test sets (\(N=128\), 48 samples per ensemble).** Positives: d=2/3/4/5 sprinklings. Hard fake 4D: random DAG tuned to \(p=0.03\) giving \(f\approx0.10,d_{\rm MM}\approx4\); KR bipartite \(p=0.18\) giving \(f\approx0.09\); stage-4 conditional-ensemble snapshots (subsampled from `win_W1_n128_sprinkle.snap`). Other negative controls: KR \(p=0.5\), layered K=4/8 (with layer-width jitter), chain. There is also an \(N=64\) supplementary set: pilot snapshots of the near-4D/near-3D/strong-link-penalty fake-4D regions and d3/d4 sprinklings.

**Threshold discipline.** The 48 d4 sprinkling samples are split in half: the calibration half (24) sets the target values, panel calibration, and thresholds (the 90th percentile of calibration distances); the test half (24) and all fake ensembles are only evaluated. Metrics: AUC (true d4 test half vs fake ensembles, with "closer to the calibration target" as the positive direction), hard-fake-4D false-positive rate FPR (fraction judged as d4 under the threshold; an undefined estimator counts as rejection), and test-half true-positive rate TPR. Errors are standard deviations across samples.

## 2. Spectral-dimension calibration: failure, and the failure mode is informative

Median \(d_s(t)\) curves (link graph) for d=2/3/4/5 sprinklings at \(N=128/256/512\):

| \(N\) | d | \(d_s(2)\) | \(d_s(4)\) | \(d_s(8)\) | \(d_s(16)\) | \(d_s(32)\) | Peak (\(t_{\rm peak}\)) |
|---:|---:|---:|---:|---:|---:|---:|---|
| 128 | 2 | 1.88 | 2.96 | 3.41 | 2.23 | 0.59 | 3.43 (7) |
| 128 | 3 | 1.99 | 3.17 | 2.99 | 0.87 | 0.07 | 3.40 (6) |
| 128 | 4 | 1.60 | 1.99 | 1.00 | 0.18 | 0.01 | 1.99 (4) |
| 128 | 5 | 0.96 | 0.86 | 0.35 | 0.07 | 0.00 | 0.99 (3) |
| 512 | 2 | 2.03 | 3.43 | 4.58 | 3.81 | 1.14 | 4.64 (9) |
| 512 | 3 | 2.28 | 4.32 | 6.14 | 1.95 | 0.09 | 6.14 (8) |
| 512 | 4 | 2.16 | 3.61 | 2.55 | 0.25 | 0.01 | 3.77 (5) |
| 512 | 5 | 1.65 | 1.95 | 0.70 | 0.05 | 0.00 | 2.00 (3) |

Three conclusions:

1. **No plateau.** \(d_s(t)\) rises to a peak and then rapidly collapses to 0 (the return probability saturates at the \(1/N\) level within a few steps). The plateau median (\(t\in[4,40]\)) at d4, \(N=128\) is only 0.07. The plateau-subtracted version of \(d_s\) diverges monotonically (the signature of exponential decay) and likewise has no plateau.
2. **The peak is non-monotonic in dimension.** The peak is highest at d=3, next at d=2, lower at d=4, and lowest at d=5. Taking the peak as the dimension would identify 3D as the highest-dimensional.
3. **The mechanism is clear: the link graph is non-local.** The mean link degree of a sprinkling grows with \(N\) (d4: 8.2 at \(N=128\), about 22 at \(N=512\), about 38 at \(N=1024\)); long links make the graph small-world/expander-like, and diffusion mixes completely within a few steps. This differs in essence from the local connections of a triangulation in CDT — spectral dimension works well in CDT and poorly on the causal-set link graph, and this is the root cause. The relation graph is denser and worse across the board.

So naive spectral dimension **cannot** be added to the panel as a dimension estimator for causal sets. But its curve features (peak, peak position, mean degree) are sensitive to structure; the next section tests its value as a discriminating feature.

## 3. Estimator benchmark (\(N=128\))

Median estimator values per ensemble:

| Ensemble | \(f\) | \(d_{\rm MM}\) | \(d_{\rm int}\) | \(d_{\rm mid}\) | Height | link frac | \(d_s^{\rm peak}\) | Mean degree |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| sprinkle d2 | 0.49 | 2.02 | 2.01 | 2.04 | 19 | 0.11 | 3.41 | 6.9 |
| sprinkle d3 | 0.23 | 2.97 | 3.01 | 3.32 | 8 | 0.37 | 3.53 | 10.5 |
| sprinkle d4 | 0.10 | 3.95 | 4.08 | 4.46 | 5 | 0.64 | 2.28 | 8.2 |
| sprinkle d5 | 0.04 | 5.04 | 4.70 | 3.91 | 4 | 0.86 | 0.96 | 4.5 |
| random DAG fake 4D | 0.12 | 3.83 | 2.00 | 2.58 | 9 | 0.24 | 1.99 | 3.5 |
| KR \(f\approx0.09\) | 0.09 | 4.12 | undefined | undefined | 2 | 1.00 | 4.42 | 11.5 |
| conditional ensemble | 0.10 | 4.00 | undefined | undefined | 2 | 1.00 | 4.50 | 12.7 |
| KR \(p=0.5\) | 0.25 | 2.88 | undefined | undefined | 2 | 1.00 | 5.18 | 32.0 |
| layered K4 | 0.65 | 1.64 | 3.35 | undefined | 4 | 0.52 | 5.34 | 41.2 |
| layered K8 | 0.80 | 1.34 | 1.82 | 1.58 | 8 | 0.24 | 4.45 | 24.5 |
| chain | 1.00 | 1.00 | 1.00 | 1.02 | 128 | 0.02 | 0.96 | 2.0 |

Single-estimator discriminating power (threshold = 90th-percentile distance on the calibration half; hard fakes = random DAG / KR \(f09\) / conditional ensemble):

| Estimator | AUC (all fakes) | AUC (hard fakes) | FPR (hard fakes) | TPR (test half) | Comment |
|---|---:|---:|---:|---:|---|
| \(d_{\rm MM}\) | 0.785 | **0.355** | **0.91** | 0.96 | Completely fooled by hard fakes; using it alone is equivalent to not screening |
| \(d_{\rm int}\) | 0.966 | 1.000 | 0.00 | 0.38 | The most fake-resistant dimension estimator; undefinedness is itself a rejection signal; but d4 variance is large (sd 0.34), so TPR under the threshold is low |
| \(d_{\rm mid}\) | 0.971 | 0.999 | 0.00 | 0.56 | Strong independent estimator; undefined on KR-type structures; saturates at d5 (3.91) |
| \(d_s^{\rm peak}\) | 0.931 | 0.821 | 0.32 | 0.92 | Not a dimension, but discriminating; the closeness of the random-DAG and d4 peaks (1.99 vs 2.28) is its blind spot |
| \(d_s^{\rm plateau}\) | 0.872 | 0.801 | 0.41 | 0.83 | The direct consequence of calibration failure; not recommended |
| Height | 0.986 | 1.000 | 0.00 | 1.00 | One of the strongest single features; but layered K4 also has height 4–5 and d5 has height 4, so used alone it is fooled by layered/d5 |
| link fraction | 0.984 | 1.000 | 0.00 | 0.88 | As above; layered K4 partially overlaps |
| width fraction | 0.933 | 0.966 | 0.11 | 0.92 | Middling |
| Mean degree (link graph) | 0.969 | 1.000 | 0.00 | 0.83 | The very quantity behind the spectral-dimension failure mechanism is itself a good feature; d2 partially overlaps |

Height scaling (ensemble fit, \(N=64\)–\(512\)): true d=2/3/4/5 give \(d_{\rm height}=1.83/2.35/3.13/3.34\), a severe systematic underestimate (at finite size the height grows more slowly than \(N^{1/d}\)); it **cannot be used as a dimension estimate**, only as a panel feature.

\(N=64\) supplementary set (medians): the near-4D region has \(d_{\rm MM}=3.62\), height 3.5, link frac 0.84, \(d_s^{\rm peak}=3.36\) (d4 calibration 1.37) — the spectral-peak feature already separates it from true d4 at \(N=64\); the near-3D basin has \(d_{\rm int}=3.08\), honestly reporting 3D; the strong-link-penalty fake 4D has \(d_{\rm int}=2.51\) and is exposed.

## 4. Panel combinations and the minimal panel

| Panel | AUC (all) | AUC (hard fakes) | FPR (hard fakes) | TPR |
|---|---:|---:|---:|---:|
| Old panel (6 observables) | 1.000 | 1.000 | 0.00 | 0.96 |
| Old panel + \(d_s^{\rm peak}\) | 1.000 | 1.000 | 0.00 | **1.00** |
| Old panel + \(d_{\rm mid}\) | 1.000 | 1.000 | 0.00 | 0.83 |
| \(d_{\rm MM}+d_{\rm int}\) | 0.997 | 1.000 | 0.00 | 0.63 |
| \(d_{\rm int}\) + height + link | 0.996 | 1.000 | 0.00 | **1.00** |
| \(d_{\rm MM}\) + height + link | 1.000 | 1.000 | 0.00 | 0.96 |

Subset search (8 candidate features, subsets of size 1–5, AUC against hard fakes): single features \(d_{\rm int}\)/height/link fraction/mean degree already reach AUC 1.0 — but this is an overfitting-style conclusion against **known** hard fakes: height is fooled by layered K4 (FPR 1.0 against that ensemble), link fraction is partially fooled by layered structures, and \(d_{\rm int}\) has FPR 0.10 against layered K4. The criterion for choosing a minimal panel should be robustness across fake types, not single-point AUC.

**Recommended minimal panel: \(d_{\rm int}\) + height + link fraction** (hard-fake AUC 1.0, all-fake AUC 0.996, FPR 0, TPR 1.00). The three measure interval-internal structure, global time scale, and local-connection fraction respectively, with non-overlapping failure modes. Old panel + \(d_s^{\rm peak}\) is the full-version recommendation: the exposure rate is already at full marks, and the spectral peak's gain shows up in TPR 0.96→1.00 (fewer false rejections of true d4), not in the exposure rate itself — the old panel already exposes hard fakes at 100%. \(d_{\rm mid}\) is suited to be a held-out validation observable (independent mechanism, strong discrimination) and is not recommended for the discovery panel (d5 saturation, undefined on KR, large variance).

Computational cost: all estimators take milliseconds to tens of milliseconds per sample at \(N=128\) (spectral features require one eigendecomposition, \(O(N^3)\), about 1 second per sample at \(N=512\)); panel cost is negligible, and the bottleneck is always sampling equilibration rather than screening.

## 5. Recommendations for the main paper's target-blind protocol

1. **Forbid certifying dimension by \(d_{\rm MM}\) alone.** Against f-tuned fake 4D it has FPR 0.91 and AUC below random (0.355) — the hard fakes are more "4D" than true d4. The protocol text should explicitly require at least one interval-internal estimator (\(d_{\rm int}\) or \(d_{\rm mid}\)) plus one global-shape observable (height or link fraction).
2. **Undefined \(d_{\rm int}\) = rejection, not missing data.** On KR/conditional ensembles \(d_{\rm int}\) is 100% undefined, and this is itself the strongest rejection signal; the protocol's candidate-retention rule should write "no large intervals" as an explicit elimination condition, avoiding the dilution that occurs when score computation skips NaN and the other observables take over (the old score's skipping logic does exactly this on the \(N=64\) near-4D snapshots, where \(d_{\rm int}\) is undefined throughout yet a score can still be computed).
3. **Spectral dimension must not enter the protocol's dimension evidence chain.** Naive link-graph spectral dimension fails calibration on causal sets (no plateau, non-monotonic peak, mechanism: non-local links). If spectral methods are used in future, they must use d'Alembertian-type diffusion and be recalibrated; \(d_s^{\rm peak}\) may serve as an auxiliary discriminating feature, but must be labelled "not a dimension".
4. **First choice for the held-out observable is \(d_{\rm mid}\).** Its mechanism is independent of \(d_{\rm int}\) (midpoint structure of the largest interval vs interval-internal \(f\)), with hard-fake AUC 0.999, making it suited to the held-out slot in the discovery/held-out division of labour.
5. **The practice of setting thresholds on a calibration set and only evaluating on a test set** should be written into the protocol's execution details; this report's split-half results show TPR 0.96 and FPR 0 under the old panel thresholds, with no sign of threshold overfitting, but the sample size (calibration 24) only supports order-of-magnitude conclusions, and formal execution (the \(N=256\) retention rule) should enlarge the calibration set and preregister the thresholds.

## 6. Limitations

- Mainly \(N=128\), with spectral calibration up to \(N=512\); the spectral-peak trend at larger \(N\) (peak growing with \(N\), peak position shifting right) does not change the direction of the "no plateau" conclusion, but the full benchmark at \(N\ge1024\) was not run.
- The fake ensembles are of known types; robustness against unknown faking methods rests on the panel-design argument of non-overlapping failure modes, not on measurement.
- Calibration/test sets of 24 samples each; the lower confidence bound on AUC=1.0 is of order 0.9; the order-of-magnitude conclusions (who can be fooled and who cannot) are robust, while precise FPR values need larger samples.
- Sprinklings use the spherical-truncation (diamond) ensemble, consistent with the four rounds; calibration bias under other truncation shapes was not tested.

---

**Overall assessment:** the spectral-dimension route does not work on the causal-set link graph, for a reason with the same origin as the lesson of the four screening rounds — causal-set connections are non-local. The good news is that the old panel is already hard enough: 100% exposure of hard fake 4D, with a minimal three-observable panel sufficing. The benchmark's real output is to turn "single observables can be faked" from experience into numbers with AUC/FPR, and to select \(d_{\rm mid}\) for the protocol's held-out slot.
