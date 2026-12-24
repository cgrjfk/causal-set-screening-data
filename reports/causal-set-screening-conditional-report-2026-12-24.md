# Causal Set Screening Dynamics, Stage 4: Conditional Ensemble Test (Fixed f≈0.09; What Is the Typical Configuration?)

## Conditional Ensemble at Fixed Ordering Fraction (Stage 4)

## English Abstract

Pinning the ordering fraction to the 4D sprinkling value $f\approx0.09$ does not yield manifoldlike typical configurations: at $N=64$ and $128$ the sampled conditional ensemble is Kleitman-Rothschild bipartite entropy structure (height $\approx2$, link fraction $\approx1.000$ vs 4D calibration $0.651$), with 0/9600 snapshots passing strict screening. Fixing the 4D ordering fraction does not imply 4D manifold structure.

**Date:** 2026-12-24
**Idea source:** aily; **execution:** Nyx
**Status:** Stage 4 complete. **Core result: after pinning the ordering fraction to the 4D sprinkling value f≈0.09, the conditional typical configuration under the uniform measure (naturally labelled) is not manifoldlike, but KR-type entropy structure** — height ≈2, link fraction ≈1.0, width fraction ≈0.50, interval dimension undefined (almost no large intervals), almost indistinguishable from the same-f KR bipartite control. At N=64 the median score_d4 is 1.97 and the strict pass rate is 0; at N=128 the median score_d4 is 3.8 and the pass rate is 0, **moving farther from the 4D calibration as N grows, not closer**. The prior subjective estimate (15%–25% probability of manifoldlike) failed.

Data/scripts: `<historical internal path>/hidden_files/screening-pilot-2026-12-24/conditional-stage4/` (`PREREGISTERED_CRITERIA.md`, `pt_sampler_cond.c`, `analyze_cond.py`, `run_formal.sh`, `run_window.sh`, `data/` about 190 MB). Nothing from the cloned repository `repo/` was used; the main paper/game were not changed, and nothing was submitted/pushed and no one was contacted. Conclusions for the Euclideanized, naturally labelled measure do not extrapolate to Lorentzian dynamics.

---

## 1. One-sentence conclusion

The first three rounds asked "does the dynamics itself choose a manifold?", and the answer was no. This stage asks a more basic question: **even if f is forcibly pinned to the 4D value, are manifoldlike configurations still dominant in configuration space?** The answer is likewise no. The conditional typical configuration is a height-2 bipartite (KR-type) structure: d_MM is pinned by f and thereby "faked" to ≈4.0–4.1, but height, link fraction, width, and interval structure all expose it as not a manifold. **A mechanism that only pins f is not enough**; manifoldlike configurations are themselves exponentially rare in the same-f configuration space (the strict pass rate is 0 at both values of N, in all windows, and under all initializations).

## 2. Methods

### 2.1 Preregistered decision criteria

Fixed before the formal runs (`PREREGISTERED_CRITERIA.md`): main window f∈[0.08,0.10], sensitivity windows [0.085,0.095] and [0.07,0.11]; manifoldlike = median score_d4 <1.5 and strict pass rate >0.3 and median d_int ∈[3.4,4.8], etc.; entropy-type = median score_d4 >2.5, or pass rate <0.05 and median d_int <2.5 (random DAG/KR signature); anything else is intermediate. Strict passing follows the first three rounds: score_d4<1.5 and d_MM∈[3.3,4.7] and d_int∈[3.1,4.9]. The score keys are the same as in the first three rounds (d_mm, d_int, height, link_frac, width_frac, nonlocal), and f does not enter the score (it is already fixed by conditioning).

### 2.2 Two implementations, cross-checked against each other

**(a) μ-umbrella PT + MBAR reweighting.** Pure uniform measure plus tilt weight e^{μR} (R=n_related, c=0), a μ ladder of 15 replicas spread around μ* (the μ giving ⟨f⟩=0.09), with the validated addable/remove-cover kernel within replicas and swaps satisfying detailed balance for the product measure. Four initializations, empty/chain/mixed/sprinkling, four runs each at N=64/128, 800,000 steps per replica. MBAR reweighting to the uniform distribution over the window.

**(b) Hard-window constrained sampling (main result).** μ=0; a candidate move is rejected if it would take R out of the window — the target distribution is exactly the uniform distribution within the window, and the MH acceptance min(1, Hastings factor) preserves detailed balance. Three in-window initializations: KR bipartite (p=0.18, f≈0.09), 4D sprinkling (f≈0.09), and random DAG (p tuned to f≈0.09); main window W1 f∈[0.08,0.10] and micro-window Wmicro f∈[0.0875,0.0925], 4 replicas × 1,200,000 steps per run, 800 snapshots per run. Ergodicity risk (connectivity of the in-window state graph) is tested by consistency of convergence across the three initializations plus first-half/second-half stability (see §3.2).

Why (b) is needed: the density of states of the window-uniform distribution grows steeply with R (d ln g/dR = −μ* ≈ 1.49), so the conditional distribution is in fact concentrated at the **upper edge** of the window (measured ⟨f⟩=0.0995/0.0999 for W1, ⟨f⟩=0.0921/0.0924 for Wmicro), and the effective sample size of MBAR reweighting is therefore very low (ESS only 3–23, below the preregistered threshold of 200). The MBAR results serve only as a cross-check; hard-window sampling samples the target distribution directly, and the snapshots are the samples.

### 2.3 Locating μ* (incidental finding)

A coarse scan found that ⟨f⟩ decreases extremely slowly with μ: as μ goes from 0 to −0.24, the sparse-branch f only drops from ≈0.25 to ≈0.20–0.22; reaching f=0.09 requires **μ\*≈−1.48 (N=64), −1.49 (N=128)**, i.e. a penalty coupling of about 1.5 per relation, not decaying with N. This itself shows that pinning f to the 4D value requires O(1) strong coupling and cannot be done perturbatively — the other side of the same coin as the "sparse-branch weight e^{−hundreds}" of stages 2/3. The μ ladder has a branch interface at μ≈−0.11 (swap acceptance dropping to 0.002–0.03), the boundary between the dense metastable branch and the KR branch; the formal ladder (μ∈[−1.8,−1.05]) lies entirely within the KR branch, with swap acceptance 0.61–0.70 and 271–288 round trips at N=64, and 0.27–0.44 and 29–39 round trips at N=128 — healthy equilibration evidence.

## 3. Results

### 3.1 Calibration (same N, 60 samples per ensemble)

| Ensemble | N=64: f / d_MM / d_int / h / lf / wf / median score_d4 / pass rate | N=128, same |
|---|---|---|
| sprinkling d=2 | 0.509 / 1.98 / 2.00 / 13.3 / 0.176 / 0.135 / 6.84 / 0 | 0.508 / 1.98 / 2.01 / 19.3 / 0.108 / 0.093 / 9.16 / 0 |
| sprinkling d=3 | 0.230 / 3.01 / 3.08 / 6.2 / 0.480 / 0.284 / 2.79 / 0 | 0.228 / 3.01 / 3.05 / 8.6 / 0.364 / 0.217 / 3.46 / 0 |
| sprinkling d=4 | 0.103 / 4.00 / 4.31 / 4.2 / 0.757 / 0.453 / 0.83 / 0.45 | 0.104 / 3.97 / 4.07 / 5.1 / 0.651 / 0.358 / 0.67 / 0.93 |
| sprinkling d=5 | 0.039 / 5.18 / 4.63 / 3.1 / 0.915 / 0.640 / 2.99 / 0.02 | 0.045 / 4.97 / 5.22 / 3.8 / 0.849 / 0.537 / 3.42 / 0 |
| KR bipartite p=0.5 | 0.254 / 2.87 / — / 2.0 / 1.000 / 0.500 / 3.09 / 0 | 0.252 / 2.88 / — / 2.0 / 1.000 / 0.500 / 4.38 / 0 |
| KR bipartite p=0.18 (f≈0.09) | 0.091 / 4.11 / — / 2.0 / 1.000 / 0.501 / 2.32 / 0 | 0.091 / 4.11 / — / 2.0 / 1.000 / 0.500 / 3.79 / 0 |
| random DAG (tuned to f≈0.09) | 0.058* / 4.67 / 1.28 / 5.5 / 0.529 / 0.434 / 2.26 / 0 | 0.080 / 4.30 / 1.90 / 8.2 / 0.304 / 0.305 / 3.46 / 0 |

(*The p grid for the N=64 random DAG did not hit f=0.09 exactly; the closest point is taken, used only as a control signature.) Note that KR p=0.18 has d_MM=4.11 — the same f necessarily gives the same d_MM, which is exactly the source of single-observable fakability; the panel exposes it through height/link fraction/interval structure.

### 3.2 Conditional typical configurations (hard-window sampling, three initializations)

| Window | N | ⟨f⟩ | median d_MM | d_int | height mean±sd | mean link frac | width frac | median score_d4 [q10,q90] | strict pass rate |
|---|---|---:|---:|---|---:|---:|---:|---|---:|
| W1 [0.08,0.10] | 64 | 0.0995 | 4.00 | undefined (0% finite) | 2.59±0.49 | 0.990 | 0.507 | 1.97 [1.82, 2.35] | 0 |
| W1 | 128 | 0.0999 | 4.00 | undefined (0% finite) | 2.02–2.05 | 1.000 | 0.500–0.511 | 3.78–3.81 | 0 |
| Wmicro [0.0875,0.0925] | 64 | 0.0921 | 4.10 | undefined (0% finite) | 2.64–2.68 | 0.989 | 0.507 | 1.96–1.97 | 0 |
| Wmicro | 128 | 0.0924 | 4.09 | undefined (0% finite) | 2.02–2.08 | 1.000 | 0.500–0.524 | 3.79–3.88 | 0 |

Equilibration evidence: the three initializations (KR / sprinkling / random DAG, with initial heights 2 / 4–5 / 6–9 and link fractions 1.0 / 0.69–0.82 / 0.26–0.39, respectively) converge to almost indistinguishable conditional distributions — median score_d4 differing by ≤0.09, mean height differing by ≤0.06, with first-half/second-half statistics stable. That is, **even starting from a true 4D sprinkling, the conditional ensemble collapses back to KR-type structure within burn-in**; manifoldlike configurations do not even form a metastable basin in this ensemble (the same pattern as the BDG-family finding of stage 3). MBAR reweighting (four initializations) gives consistent numbers (median score 1.92–1.99 at N=64, 3.78–3.84 at N=128, pass rate 0 throughout), but with low ESS, serving only as a check.

Comparison with the controls: the conditional typical configuration almost coincides with the same-f KR bipartite p=0.18 (N=128: height 2.0 vs 2.0, lf 1.000 vs 1.000, wf≈0.51 vs 0.500, score 3.8 vs 3.79); it differs from the 4D sprinkling in height (2.0 vs 5.1), link fraction (1.000 vs 0.651), width (0.51 vs 0.358), and interval structure (no large intervals vs d_int=4.07). Nor is it random-DAG-type (that has height 8.2, lf 0.304) — it is pure bipartite entropy structure.

### 3.3 Verdict (by the preregistered criteria)

- **N=128: entropy-type** (median score_d4 3.8 > 2.5, pass rate 0). Unambiguous.
- **N=64: entropy-type** (pass rate 0, d_int finite on 0% of snapshots — more extreme than "median d_int <2.5": there is simply no measurable interval structure; height/link fraction carry the KR signature). The median score of 1.97 alone falls in the intermediate band; this is the known limitation of the panel's discriminating power at N=64 (large calibration sd), already noted in round 1.
- **Trend: drifting away with N.** Median score_d4 1.97→3.8, height 2.6→2.0 (falling ever further behind the 4D calibration 4.2→5.1), link fraction 0.99→1.00. The conditional typical structure does not approach 4D; it becomes more purely bipartite.

### 3.4 Incidental quantities: the cost of pinning f

- μ\*(64)=−1.48, μ\*(128)=−1.49: the required relation-penalty coupling is O(1) and does not decay with N.
- Free-energy cost (rough TI/Legendre estimate, integrating along the KR-branch ⟨f⟩(μ) curve; order-of-magnitude estimate): −ln P_uniform(f≈0.09) ≈ 225 (N=64), ≈850±50 (N=128), i.e. about 0.10–0.11 per pair of elements. Under the uniform ensemble, the probability that f lands at the 4D value is of order e^{−O(N²)} — the quantitative statement of the entropy phase at f≈0.25 overwhelming everything.
- Fraction of manifoldlike (strictly passing) configurations within the conditional ensemble: 0 at both values of N (800 snapshots per window per initialization, 9600 snapshots in total, none passing; and undefined d_int makes passing structurally impossible — passing requires d_int∈[3.1,4.9]).

## 4. Implications for subsequent directions

This stage was a "life-or-death judge" test, and its verdict is: **configuration space itself (under the naturally labelled measure) is not on the manifold's side, even with f pinned correctly.** Subjective probabilities for the various directions are updated accordingly (estimates, not statistics):

- **Mechanisms that only pin f** (e.g. a chemical potential for the number of relations, f-constrained dynamics): essentially closed. Pinning f correctly yields KR structure.
- **Unlabelled measure**: rises in relative importance. It is the only lever that directly changes the configuration-counting weights and weakens the KR entropy advantage; this stage's result shows that what needs changing is precisely the counting itself. But the magnitude question remains: what must be overturned is an entropy difference of e^{O(N²)} (about 0.1 per pair), and whether the unlabelled reweighting factor (automorphism groups) is large enough needs estimating first. The probability stays at the 20%–30% level, but it is now the first-choice validation target under "estimate the magnitude before investing".
- **CDT-style layered restriction**: probability stays the highest (40%–50%), and this stage's result actually supports it — since free configuration space does not produce manifolds, forcibly adding structure (layering) is exactly why CDT succeeded in the neighbouring field. The cost remains a discount on explanatory power.
- **Growth dynamics**: stays at 10%–20%. Growth rules bypass equilibrium counting, but this stage shows that equilibrium counting suppresses manifolds by O(N²), so a growth rule needs a selection effect of the same magnitude.
- **Actions containing N5+/non-interval terms**: downgraded. An action must discriminate manifolds among same-f configurations and overcome an O(N²) entropy difference; linear combinations of interval abundances were essentially ruled out in the first three rounds, and non-interval terms (such as a height penalty) are in essence a move in the CDT direction.

## 5. Limitations

1. MBAR reweighting ESS is low (3–23); the main conclusion rests on hard-window sampling. Hard-window ergodicity is supported by consistency across three initializations, with no rigorous connectivity proof — but the three initializations include two starting points far from KR, manifold and random DAG, so the consistency is strong evidence.
2. Snapshot spacing is 25 sweeps (5000 steps), with no ESS correction for autocorrelation between snapshots; the pass-rate-0 conclusion is insensitive to correlation (structurally impossible), and distributional quantiles are descriptive statistics.
3. ΔF_pin is a rough TI estimate (KR-branch curve integral + interpolation over μ∈[−0.72,0]); only the order of magnitude is reported.
4. Only one conditioning value, f≈0.09, and two values of N were tested; naturally labelled, Euclideanized. Under the unlabelled measure the conditional typical configuration could be completely different — that is exactly what should be estimated next.

**Overall assessment:** after four rounds the picture is complete: the all-negative action family has a finite-size manifoldlike region whose weight collapses (stage 2), the cancelling family does not even have a metastable branch (stage 3), and this stage shows that the root cause lies in configuration counting itself — at the same f the typical configuration is KR bipartite structure, and manifoldlike configurations are exponentially rare. aily's screening idea has now localized the problem to the bottom layer: either change the counting (unlabelled measure), add structure (CDT layering), or change the mode of generation (growth dynamics). Further screening of actions within the naturally labelled equilibrium ensemble has very low expected return.
