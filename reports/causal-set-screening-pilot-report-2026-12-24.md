# Causal-Set Screening Dynamics Pilot Report

## Screening Dynamics Pilot Report (Stage 1)

## English Abstract

We scan generalized interval-abundance actions $S=\sum c_kN_k$ at $N=64$ with an exactly validated addable/cover sampler. No stable four-dimensional manifold phase is found; a finite-size near-4D candidate region ($d_{\rm MM}\approx3.6$) sits against a first-order-like boundary, and a cleaner near-3D basin appears. $N=128$ rechecks are strongly hysteretic.

**Date:** 2026-12-24
**Idea:** aily; **Execution:** Nyx
**Status:** The first pilot round is complete; the conclusion is that **no stable four-dimensional manifold phase was found**, but an equilibrated near-four-dimensional (d≈3.5) candidate region and an equilibrated near-three-dimensional region were found at N=64, while N=128 rechecks are blocked by strong hysteresis / lack of equilibration.

Raw data, scripts and logs: `<historical internal path>/hidden_files/screening-pilot-2026-12-24/` (`screen_sampler.c`, `pilot.py`, `reconstruct_scan.py`, `data/`, about 55 MB). No content from the cloned repository under that directory was used; the sampler and analysis code are independent implementations from this round. The main paper and the game were not modified, and nothing was submitted/pushed and no one was contacted.

---

## 1. One-sentence conclusion

Under the naturally labelled poset measure and the generalized action \(S=c_1N_1+c_2N_2+c_3N_3+c_4N_4\) (\(N_k\) is the number of relations with \(k-1\) elements in their interior, weight \(e^{S}\)):

- **The BDG2, BDG4 and link-only landmarks and the random directions** give no four-dimensional-like typical phase at N=64; the entropy phase is a bipartite-type structure of height ≈2 and ordering fraction \(f\approx0.25\), and the action phase is a dense layered / near-total-order structure.
- Along the "relation penalty + link penalty" direction (\(c\) all negative, \(c_1\) more negative) there is a region **equilibrated under both initializations at N=64**, with typical configurations \(f\approx0.14\)–\(0.16\), \(d_{\rm MM}\approx3.5\)–\(3.6\), height ≈3.5–4.2 and link fraction ≈0.7–0.85, closest to the four-dimensional sprinkling calibration (\(f=0.093\), \(d_{\rm MM}=4.10\), height 4.0, link fraction 0.77), but **the dimension is systematically low by about 0.5 and \(f\) is high by about 50%**, and the strict screening pass rate is ≤3%.
- The same region shows **strong hysteresis at N=128**: the empty initialization stays on the sparse branch (\(f\approx0.13\)–\(0.18\), \(d_{\rm MM}\approx3.3\)–\(3.7\)), the chain initialization stays on the dense branch (\(f\approx0.37\)–\(0.69\)), with no drift and no tunnelling within 800k steps. N=128 is therefore **undetermined**: one can neither claim that the candidate phase is stable with N nor that it disappears.
- There is also an equilibrated **near-three-dimensional region** (e.g. \(c=(-1.0,-0.2,0.2,-0.2)\): \(f=0.234\), \(d_{\rm MM}=2.98\), interval dimension 3.08, link fraction 0.47, panel distance 0.61 to the three-dimensional sprinkling calibration), a cleaner stable basin in the target-blind sense.

**Verdict: mainly H1 (finite-size candidate, not a continuum phase), with an H3 (non-four-dimensional stable phase) signal; H2 (candidate four-dimensional manifold phase) does not hold; H0 cannot be fully excluded** — because N=128 is not equilibrated and only a low-dimensional subset of parameter space was scanned.

## 2. Methods

### 2.1 Sampler and exact validation

- State: a poset on N naturally labelled elements (relations allowed only for \(i<j\)); the base measure is the uniform measure on naturally labelled posets.
- Kernel: addable single-relation addition / cover-relation deletion, each move type with probability 1/2, empty branch self-loops, Hastings factors \(n_a(x)/L(y)\) and \(L(x)/n_a(y)\) respectively.
- Exact-enumeration validation at small N (enumerating all naturally labelled posets, 96,428 states at N=7 and 4,824 at N=6; three sets of random nonzero coefficients; 3 million steps sampled per set, batch-means errors):

| Case | Coefficients c | f exact | f sampled | z | Action exact | Action sampled | z |
|---|---|---:|---:|---:|---:|---:|---:|
| 0 (N=7) | (-0.30, 0.50, -0.20, 0.10) | 0.44571 | 0.44354±0.00173 | -1.26 | -0.6766 | -0.6615±0.0124 | 1.23 |
| 1 (N=7) | (0.15, -0.35, 0.45, -0.25) | 0.43579 | 0.43544±0.00188 | -0.19 | 0.9385 | 0.9266±0.0090 | -1.32 |
| 2 (N=6) | (-0.80, 1.20, -0.60, 0.30) | 0.49340 | 0.49331±0.00238 | -0.04 | -0.7294 | -0.7396±0.0226 | -0.45 |

All moments (f, height, N1–N4, action) have |z|≤1.32; the sampler agrees with the exact distribution. Note: this validates that the **target distribution is correct**; it does not guarantee fast mixing at large N — the latter is precisely the main limitation of this pilot.

### 2.2 Screener calibration (N=64, 40 sprinkling samples per dimension; N=128, 24 samples per dimension)

Observable panel: ordering fraction f, Myrheim–Meyer dimension \(d_{\rm MM}\), interval dimension \(d_{\rm int}\) (inversion of the ordering fraction inside intervals), height, Mirsky rank width fraction, link fraction, nonlocal diagnostic. The panel distance is the standardized RMS z-score relative to the four-dimensional calibration means (sd taken as the larger of the calibration sd and a floor).

N=64 calibration (means):

| Ensemble | f | d_MM | d_int | Height | link frac | width frac |
|---|---:|---:|---:|---:|---:|---:|
| sprinkling d=2 | 0.504 | 1.99 | 2.02 | 12.8 | 0.179 | 0.138 |
| sprinkling d=3 | 0.234 | 2.99 | 3.06 | 6.5 | 0.489 | 0.282 |
| sprinkling d=4 | 0.093 | 4.10 | 4.33 | 4.0 | 0.769 | 0.469 |
| sprinkling d=5 | 0.047 | 4.95 | 4.52 | 3.2 | 0.906 | 0.619 |
| layered K=3 | 0.677 | 1.59 | — | 3.0 | 0.677 | 0.344 |
| layered K=8 | 0.889 | 1.19 | 1.46 | 8.0 | 0.250 | 0.125 |
| KR bipartite p=0.5 | 0.251 | 2.88 | — | 2.0 | 1.000 | 0.500 |
| Random DAG p=0.03 | 0.059 | 4.66 | 1.37 | 5.4 | 0.513 | 0.456 |

N=128 four-dimensional sprinkling: f=0.100, d_MM=4.02, d_int=4.12, height 5.0, link fraction 0.660. A random DAG at N=128, p=0.03 has f=0.117, d_MM=3.84 (faking four dimensions), but d_int=1.94, height 9.1 and link fraction 0.241, and is clearly exposed by the panel. **A single indicator can be faked; the multi-observable panel works**, as the proposal expected. Limitation: at N=64 the calibration sd of the four-dimensional d_int reaches 0.84 and the nonlocal diagnostic is often missing because there are too few large intervals, so the panel's discriminating power at N=64 is weaker than at N=128.

### 2.3 Parameter-scan design

- Coarse scan (N=64, 250k steps/chain, burn-in 50k, dual initialization empty/chain): BDG2 (β=0–0.30), BDG4 (β=0.01–0.12), link-only, BDG2↔BDG4 interpolation, 28 random directions biased toward link penalty × 2 strengths. 83 points were planned; CPU throttling stopped the scan after 63 points (all landmarks + more than half the random directions), the remainder being redundant random directions; all completed points were reconstructed and archived.
- Stages 2/3 (600k steps/chain): relation-penalty family \(c=(-a,-a,-a,-a)\), strong link penalty, N2-reward family, negative BDG2, mixed family, 24 points in total.
- Stages 4 to 6 (1.5M steps/chain): local refinement along the most promising directions, 16 points in total; plus 4 points with 3M-step long chains.
- N=128 rechecks: 5 candidate/control points at the original coefficients + 4 coefficient-scaled (×1/2, ×3/4) points, 800k steps/chain, dual initialization.
- Equilibration criterion (declared in advance): dual initialization \(|\Delta f|<0.03\) and panel-distance difference <0.75. Non-equilibrated points are never treated as discoveries, only as phase-diagram/hysteresis records.
- Strict pass criterion: single-snapshot panel distance <1.5 and d_MM∈[3.3,4.7] and d_int∈[3.1,4.9].

At N=64 there were 107 point runs (103 distinct parameter points), of which 19 met the equilibration criterion; the strict pass rate at all points was ≤3%.

## 3. Results

### 3.1 Phase-diagram-style negative result: landmarks and random directions

- β=0 (uniform measure): empty branch f≈0.24, height≈2.4, link fraction≈0.99; chain branch f≈0.39. The two initializations do not converge within 250k steps — **this kernel's mixing time at N=64 far exceeds 250k steps**, the most pervasive phenomenon throughout.
- As BDG2 β increases: the empty-branch f rises from 0.24 to 0.36 (β=0.30), the chain branch rises to 0.82 with height 15.3; i.e. the BDG2 action phase is a dense, tall layered structure, not a four-dimensional manifold phase. BDG4 is similar and steeper (chain-branch f=0.95 at β=0.12).
- link-only (c1=-0.02…-0.40): the score improves as the penalty strengthens (best score 2.70), but f remains ≈0.24–0.31 and d_MM≈2.6–2.9.
- Random directions (β=0.06/0.14): all have score≈3.0–3.5, pass rate 0, and none equilibrates; typical configurations remain bipartite-type structures of height 2–3.

### 3.2 Equilibrated near-four-dimensional candidate region (found target-aware)

The relation-penalty family pushes the system away from the bipartite-type entropy phase. The equilibrated points with the smallest panel distances (N=64, 1.5M steps/chain):

| Parameter point | c | score | Pass rate | f (empty/chain) | d_MM | d_int | Height | link frac |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| rellink2_x1.75 | (-1.05,-0.35,-0.35,-0.35) | 1.32 | 0.01 | 0.137/0.136 | 3.62/3.64 | —/5.01 | 3.5/3.5 | 0.83/0.85 |
| rellink_var2 | (-0.90,-0.20,-0.40,-0.40) | 1.51 | 0.02 | 0.155/0.157 | 3.48/3.46 | 3.26/4.03 | 3.5/3.7 | 0.83/0.81 |
| rellink_c2less | (-1.05,-0.15,-0.35,-0.35) | 1.57 | 0.03 | 0.155/0.156 | 3.48/3.47 | 3.13/3.32 | 4.2/4.1 | 0.71/0.70 |
| rellinkvar_x1.25 | (-1.00,-0.125,-0.375,-0.375) | 1.58 | 0.01 | 0.159/0.160 | 3.44/3.44 | 3.37/3.41 | 4.0/4.0 | 0.71/0.71 |
| rellink2_x1.5 | (-0.90,-0.30,-0.30,-0.30) | 1.62 | 0.01 | 0.151/0.150 | 3.51/3.52 | 3.72/5.29 | 3.5/3.3 | 0.86/0.89 |

Acceptance rates are 0.75–0.91 and the dual-initialization f difference is ≤0.002; these points are genuinely equilibrated at N=64. But relative to the four-dimensional calibration the dimension is systematically low by about 0.5 and f is high by about 50%: this is a **finite-size region between three and four dimensions**, not a four-dimensional phase. Scaling the coefficients further along the same direction to ×1.85–×2 immediately replaces equilibration with hysteresis (empty branch f=0.124–0.131, d_MM=3.68–3.74; chain branch f=0.25–0.51), showing that the region sits tight against a first-order-like boundary and the basin is narrow in the coefficient direction.

### 3.3 Fake-four-dimensional region

The empty branch under a strong link penalty can give d_MM≈4.5 (linkstrong_a3.2: f=0.067, d_MM=4.49), but d_int=1.73, link fraction=0.53, and the chain branch has f=0.657 — a typical single-indicator fake plus non-equilibration, of the same kind as the random-DAG negative control. All non-equilibrated points with d_MM in [3.5,4.7] belong to this class.

### 3.4 Equilibrated near-three-dimensional region (target-blind signal)

Several equilibrated points have panel distances to the three-dimensional calibration far smaller than to the four-dimensional one: sparse_mix \(c=(-1.0,-0.2,0.2,-0.2)\) has distance d3=0.61, d4=3.35 (3M-step long-chain recheck agrees: f=0.234/0.237, d_MM=2.98/2.96, d_int=3.08/3.05, height 5.4/5.5, link fraction 0.47/0.47; three-dimensional calibration f=0.234, d_MM=2.99, d_int=3.06, height 6.5, link fraction 0.489). linkstrong_a0.8/a1.6 and the n2rew family also fall at d≈2.5–3.0. **In the action family explored, the cleanest stable manifoldlike basin is three-dimensional, not four-dimensional** — consistent with the picture in the dimensionally restricted literature that manifold phases arise more easily in low dimensions.

### 3.5 N=128 rechecks: strong hysteresis, undetermined

| Parameter point | c | f (empty/chain) | d_MM (empty/chain) | Height | link frac |
|---|---|---:|---:|---:|---:|
| rellink2_x1.75 | (-1.05,-0.35,-0.35,-0.35) | 0.125/0.693 | 3.74/1.55 | 3.3/21.0 | 0.95/0.07 |
| rellink_c2less | (-1.05,-0.15,-0.35,-0.35) | 0.135/0.577 | 3.64/1.81 | 4.0/15.2 | 0.84/0.11 |
| rellink2_x1.75 ×1/2 | (-0.525,-0.175,-0.175,-0.175) | 0.176/0.411 | 3.32/2.26 | 3.1/5.5 | 0.97/0.42 |
| sparse_mix ×1/2 | (-0.5,-0.1,0.1,-0.1) | 0.198/0.373 | 3.17/2.38 | 3.7/5.2 | 0.86/0.46 |
| BDG2 β=0.06 | (-0.12,0.24,-0.12,0) | 0.224/0.476 | 3.03/2.06 | 3.9/6.0 | 0.91/0.40 |

Neither branch drifts within the 500k-step recording window (e.g. at the ×1/2 point the chain-branch f is stable at 0.404–0.417). Note that when the coefficients are not scaled with N, the action strength relative to entropy grows with N (\(N_k\) grows with the number of relations, with no BDG-style cancellation), so the original coefficients at N=128 are effectively a stronger coupling; hysteresis persists after ×1/2 scaling. The empty-branch observables show no clear collapse with N (f 0.137→0.125–0.176, d_MM 3.63→3.32–3.74), but **without equilibration there is no typicality conclusion**: it is unknown which branch dominates and with what weights.

## 4. Verdict and interpretation boundaries

- **H2 (candidate four-dimensional manifold phase): does not hold.** No equilibrated point's typical configuration passes the strict screening; the best equilibrated region has dimension ≈3.5.
- **H1 (finite-size candidate, not a continuum phase): holds.** An equilibrated near-four-dimensional region exists at N=64, but it sits tight against a phase boundary, the basin is narrow, the dimension is low, and its typicality cannot be confirmed at N=128.
- **H3 (non-four-dimensional stable phase): there is a signal.** The near-three-dimensional basin is equilibrated at N=64 with a clean panel match; it likewise lacks N=128 equilibration confirmation.
- **H0 (no stable manifold phase): cannot be excluded.** Only a low-dimensional subset of parameter space was scanned (all-negative coefficient family + landmarks + random directions), N=128 is nowhere equilibrated, only the naturally labelled uniform measure was used, and conclusions from the Euclideanized ensemble cannot be extrapolated to Lorentzian dynamics.
- target-aware and target-blind must be separated: the near-four-dimensional region was found by searching against the four-dimensional calibration score (target-aware) and counts only as engineering localization; the near-three-dimensional basin appeared, without specifying a dimension, as the cleanest equilibrated panel match (a target-blind signal), although its dimension identification still used the calibration panel.

## 5. Limitations

1. **Mixing time is the number-one limitation.** The single-relation-move kernel needs >250k steps at N=64 and far more than 800k steps at N=128 to cross between branches; near the transition it shows first-order-like hysteresis. Without parallel tempering / Wang–Landau / umbrella sampling, the relative branch weight \(P_N\) cannot be measured and the proposal's core scaling test cannot be completed.
2. The coarse scan completed only 63/83 random-direction points (CPU throttling), and the random-direction strength cap β=0.14 is weak; the strong-coefficient region was filled in by later systematic families.
3. The N=64 panel has limited discriminating power: the d_int calibration sd is large and the nonlocal diagnostic is often missing; the pass rate is sensitive to missing d_int.
4. No convention for scaling coefficients with N was preregistered: both the original coefficients and ×1/2 were tried, but there was no systematic \(c(N)\) scaling hypothesis.
5. Only the naturally labelled measure was used; under the unlabelled isomorphism-class measure the phase diagram could be entirely different.
6. The snapshot interval is 10k steps and no ESS correction was made for autocorrelation between snapshots; the pass rate is a descriptive statistic, not an independent-sample fraction.

## 6. Next steps (ranked by cost-effectiveness)

1. **Fix the sampling first, then talk about the phase diagram.** Run parallel tempering (along the coefficient-scaling direction) or umbrella/Wang–Landau with f/action as the order parameter at the candidate directions, and measure the free-energy difference between the two branches and \(P_N\) at N=64 and 128. This is the key step separating H1 from H0 and is expected to be the most expensive step in the pilot.
2. If the sparse-branch weight does not collapse with N, proceed to N=256 and held-out observables (spectral dimension, propagator, thinning stability); if it collapses, tighten the conclusion to H0/H1 and write up the negative result.
3. Do finite-size scaling on the near-three-dimensional basin separately: it may be the only genuine manifold phase in this action family, and confirming it would calibrate the whole method (a positive control).
4. Preregister the \(c(N)\) scaling (suggested: \(c\propto1/N\) and constant c in parallel) and the screening thresholds, then run the formal scan; also complete the strong-coupling region for the random directions.
5. Measure sensitivity: compare phase locations under naturally labelled versus unlabelled counting, at least at small scale.

**Overall assessment:** aily's screening idea produced a genuine signal — screening dynamics really can localize equilibrated manifoldlike regions, and the multi-observable panel can expose fake four-dimensionality; but the signal points to a three-dimensional basin and a near-four-dimensional finite-size region tight against a phase boundary, not to a stable four-dimensional phase. The next bottleneck is not the idea but the sampling.
