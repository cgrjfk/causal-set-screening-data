# Screening Dynamics for a Four-Dimensional Manifold Phase: A Negative Result

> ⚠️ **CORRECTION — μ-umbrella ΔF values withdrawn; do not cite quantitatively.**
> **EN:** The μ-umbrella \(\Delta F\) values in this report are **superseded**: the occupancy method was falsified by later runs (sign instability at fixed parameters; the interface is pinned by initialization parity). They are retained only as an audit trail and **must not be cited quantitatively** — qualitative indication only. The qualitative conclusions rest on hysteresis, metastable-branch structure, zero strict pass rates, the KR conditional-ensemble structure, and the \(N^2\)-penalty / entropy–dense-pincer mechanisms. See the correction note in the synthesis report and §6 of the manuscript.

## Synthesis report on four rounds of screening a generalized causal-set action family

**Date:** 2026-12-24
**Idea:** aily; **Execution:** Nyx
**Status:** Four rounds complete; the project is closed. The conclusion is a negative result: within the explored subspace of the interval-abundance linear action \(S=\sum_{k=1}^{4}c_kN_k\), under the naturally labelled measure and the Euclideanized equilibrium ensemble, there is no parameter region in which four-dimensional (or three-dimensional) manifoldlike configurations form a stable typical phase; the equilibrium weight of manifoldlike configurations collapses exponentially with \(N\), and the root cause lies in configuration counting itself — even with the ordering fraction forcibly pinned to its four-dimensional value, the conditional typical configuration is still a Kleitman–Rothschild-type entropy structure.

---

## English Abstract

**Screening dynamics for a four-dimensional manifold phase in causal sets: a negative result.** We ask whether a simple generalized action \(S=\sum_{k=1}^{4}c_kN_k\), built from interval abundances \(N_k\), can make four-dimensional manifoldlike causal sets typical rather than rare, with typicality surviving as \(N\) grows. Working in the Euclideanized equilibrium ensemble over naturally labelled posets, with an exactly validated addable/cover Metropolis–Hastings sampler and a multi-observable screener calibrated against sprinklings and negative controls, we report four rounds of tests. (1) A scan at \(N=64\) finds an equilibrated near-four-dimensional region (\(d_{\rm MM}\approx3.6\), \(f\approx0.137\), strict pass rate \(\le3\%\)) tight against a first-order-like boundary, and a cleaner near-three-dimensional basin; \(N=128\) is strongly hysteretic. (2) Parallel tempering with a \(\mu\)-umbrella ladder and branch thermodynamic integration measures the sparse–dense free-energy difference: for the near-4D direction \(\Delta F=F_{\rm sparse}-F_{\rm dense}\) flips from \(\approx-39\) at \(N=64\) to \(\approx+420\) at \(N=128\) (sparse weight \(\sim e^{-420}\), pass fraction \(P_N\approx0\)); the near-3D basin likewise gives \(\approx+450\), and \(c\propto1/N\) scaling remains dense-dominated (\(+40\) to \(+55\)). The collapse mechanism is the \(O(N^2)\) interval count of the sparse branch penalized by all-negative coefficients. (3) BDG-style sign-alternating (cancelling) actions remove the \(N^2\) penalty on matched-dimension sprinklings, but the competition becomes the \(O(N^2)\)-entropy KR phase versus the dense branch: 74 points at \(N=64\) all have strict pass rate 0, and at \(N=128\), \(\Delta F\approx+290\) (BDG4) and \(\approx+429\) (a linear-programming-designed moment-cancelling direction); the sparse branch itself is entropy-like, so manifoldlike configurations do not even form a metastable branch. (4) In the conditional ensemble with ordering fraction pinned to the 4D sprinkling value \(f\approx0.09\), the typical configuration is still a height-\(\approx2\) bipartite KR structure (at \(N=128\): link fraction \(1.000\) vs.\ calibration \(0.651\), interval dimension undefined, panel score median \(3.8\), strict pass \(0/9600\) snapshots), drifting away from four-dimensionality as \(N\) grows; even sprinkling initializations collapse back to KR. We conclude that within the explored action family, measure, and \(N\le128\), there is no stable manifold phase (hypothesis H0 strengthened; H1/H3 hold only as finite-size phenomena; H2 rejected), and that the obstruction lies in configuration counting itself. Not excluded are the \(\beta=O(1)\) strong-coupling corner (sampling-inaccessible), actions with \(N_{5+}\) or non-interval terms, the unlabelled measure, layer-restricted (CDT-style) ensembles, growth dynamics, and Lorentzian quantum summation.

---

## 1. Problem and approach

### 1.1 From screening configurations to screening dynamics

The starting point was a question from aily: if no causal-set dynamics can be found that naturally yields effective four-dimensional spacetime, can four-dimensional-like configurations instead be "screened" out?

Screening individual configurations is technically trivial — any nonempty screening condition defines a conditional ensemble — but weak in explanatory power: if four-dimensional-like configurations are exponentially rare in the original ensemble, screening is just conditioning or anthropic selection and does not explain why dynamics would produce them. The project therefore upgraded the question to **screening dynamics**: search generalized-action parameters

\[
S_c(C)=\sum_{k=1}^{4}c_kN_k(C),\qquad \text{weight}\propto e^{S_c(C)},
\]

where \(N_k\) is the number of relations with \(k-1\) elements in their interior (interval abundances), and the BDG action is just one point in parameter space (BDG2 \(=(-2,4,-2,0)\), BDG4 \(=(-1,9,-16,8)\); the constant term \(+N\) does not affect sampling and is dropped). The success criterion is not sampling individual configurations with \(d_{\rm MM}\approx4\), but the existence of a finite-width parameter region in which the strict screening pass rate

\[
P_N(c)=\Pr_{C\sim\pi_{N,c}}[\,C\text{ passes the multi-observable manifoldlike screening}\,]
\]

does not collapse as \(N\) grows, and the parameter region does not drift or shrink to a fine-tuned point. This turns the problem from "looking for a needle in a haystack" into "looking for a phase", and it is falsifiable: collapse of \(P_N\) or disappearance of the candidate basin with \(N\) is a rejection.

### 1.2 Hypotheses and discipline

The proposal declared four hypotheses in advance: **H0**, no stable manifold phase exists; **H1**, a finite-size candidate basin exists but is not a continuum phase; **H2**, a candidate four-dimensional manifold phase exists (\(P_N\) stays \(O(1)\), multi-scale dimensions agree, held-out observables pass); **H3**, a non-four-dimensional stable continuum-like phase exists.

In discipline it follows the main paper's target-blind protocol framework: this project is an execution engine inside that protocol, not a new protocol. Two routes are reported separately — target-aware (using four-dimensional calibration to locate candidate regions, an engineering search) and target-blind (not specifying a dimension, first discovering equilibrium basins and then identifying their dimension); only the latter, or the former passing strict held-out validation, supports an "emergence" interpretation. Embedding and the Einstein equations play no part in candidate selection. Non-equilibrated runs are never treated as discoveries, only as phase-diagram/hysteresis records; conditional observables (averages within one branch) do not masquerade as a typical phase.

### 1.3 The logical chain of the four rounds

The four rounds are not repeated scans but successively tightening questions:

1. **Pilot scan**: is there an equilibrated manifoldlike region in parameter space? (Yes, one near-four-dimensional and one near-three-dimensional, but \(N=128\) is not equilibrated and undetermined.)
2. **Parallel tempering to measure free energies**: how much weight do these regions' sparse branches still carry at \(N=128\)? (Collapsed to order \(e^{-420}\); the mechanism is the all-negative coefficients' \(N^2\) penalty.)
3. **BDG-style cancelling action family**: with the collapse mechanism removed, does a manifold phase exist? (The cancellation holds, but the entropy phase and the dense branch close in from both sides; there is not even a metastable branch.)
4. **Conditional ensemble**: setting dynamics aside and forcibly pinning \(f\) to its four-dimensional value, which side is configuration space itself on? (The KR entropy structure; the root cause is in the counting.)

## 2. Methods and basis for credibility

The value of a negative result depends on whether the methods are trustworthy: whether the sampler samples the right distribution, whether the screener exposes fakes, whether the equilibration criteria are strict, and whether the free-energy-difference errors are smaller than the scale of the conclusions. This section summarizes the basis shared by the four rounds.

### 2.1 Sampler and exact validation

The state space is posets on \(N\) naturally labelled elements (relations allowed only for \(i<j\)), and the base measure is the uniform measure on naturally labelled posets. The sampling kernel is addable single-relation addition / cover-relation deletion: each move type is chosen with probability \(1/2\), an empty branch self-loops (no re-draw), and the Hastings factors are \(n_a(x)/L(y)\) and \(L(x)/n_a(y)\) respectively. This kernel satisfies detailed balance and addition/deletion are exact inverses — it is precisely the corrected kernel from the main-paper work (the original closure-addition kernel does not satisfy detailed balance and the associated old dynamical numbers have been withdrawn; all numbers in this project come from an independent implementation of the corrected kernel).

Exact-enumeration validation at small \(N\): all 96,428 naturally labelled posets at \(N=7\) and all 4,824 at \(N=6\); under three sets of random nonzero coefficients, the sampled moments of \(f\), height, \(N_1\)–\(N_4\) and the action all agree with the exact values (\(|z|\le1.32\), batch-means errors). The parallel-tempering implementation was separately validated at \(N=7\): target-replica moments agree with exact enumeration (\(|z|\le0.75\)), and MBAR/TI/BAR free-energy differences are 6.098/6.101/6.101 against the exact value 6.073. This validates that the **target distribution is correct**; slow mixing at large \(N\) is a separate matter, handled head-on by the equilibration criteria and free-energy measurements (§2.3, 2.4), not by assumption.

### 2.2 Screener calibration and negative controls

Observable panel: ordering fraction \(f\), Myrheim–Meyer dimension \(d_{\rm MM}\), interval dimension \(d_{\rm int}\) (inversion of the ordering fraction inside intervals), height, Mirsky rank width fraction, link fraction, nonlocal diagnostic. The panel distance (score) is the standardized RMS \(z\)-score relative to the calibration means. Strict pass criteria (the same in all four rounds): single-snapshot score\(_{d4}<1.5\), \(d_{\rm MM}\in[3.3,4.7]\) and \(d_{\rm int}\in[3.1,4.9]\).

The key calibration conclusion is that **a single indicator can be faked, while the multi-observable panel works**: a random DAG at \(N=64\) (\(p=0.03\)) gives \(d_{\rm MM}=4.66\) and at \(N=128\) gives 3.84, apparently four-dimensional, but \(d_{\rm int}=1.37\)/\(1.94\), height and link fraction expose it clearly. Four-dimensional sprinkling calibration (independently sampled in each round; small numerical differences, conclusions unaffected): at \(N=64\), \(f\approx0.09\)–\(0.10\), \(d_{\rm MM}\approx4.0\)–\(4.1\), \(d_{\rm int}\approx4.3\), height \(\approx4.0\)–\(4.2\), link fraction \(\approx0.76\)–\(0.77\); at \(N=128\), \(f\approx0.10\), \(d_{\rm MM}\approx4.0\), \(d_{\rm int}\approx4.1\), height \(\approx5.0\)–\(5.1\), link fraction \(\approx0.65\)–\(0.66\). Known limitation: at \(N=64\) the \(d_{\rm int}\) calibration standard deviation is large (about 0.84) and the nonlocal diagnostic is often missing, so the panel's discriminating power is weaker than at \(N=128\) — Round 4's \(N=64\) score median of 1.97 must be read against this background (§3.4).

### 2.3 Equilibration criteria

Declared in advance: dual initialization (empty/chain, or the conditional ensemble's KR/sprinkling/random-DAG triple initialization) counts as equilibrated only if \(|\Delta f|<0.03\) and the panel-distance difference is \(<0.75\); PT runs additionally report swap acceptance rates and walker round-trip counts. Label round trips are not branch crossings — Stages 2 and 3 explicitly distinguished the two (runs with round trips that stay on the same branch throughout support no equilibration conclusion). The cost of this discipline is that many runs are judged non-equilibrated; the benefit is that every surviving "equilibrated" claim is checkable.

### 2.4 Measuring free-energy differences and their errors

Branch weight is the core quantity. \(\lambda\)-PT along coefficient scaling has healthy swap rates (0.27–0.48) and round trips, but **cannot cross branches**: empty initialization stays sparse throughout and chain stays dense, and branch mixing is slow even in the uniform measure at the low-\(\lambda\) end. \(\Delta F=F_{\rm sparse}-F_{\rm dense}\) was therefore measured instead by order-parameter umbrella-PT: fix the target \(c\), use a ladder in \(\mu\cdot n_{\rm related}\) (\(\mu<0\) penalizes the relation count and forces sparsity), locate the branch interface \(\mu^*\) with mixed initialization, and branch thermodynamic integration

\[
\Delta F(0)=\int_{\mu^*}^{0}\big(\langle R\rangle_{\rm dense}-\langle R\rangle_{\rm sparse}\big)\,d\mu
\]

gives the free-energy difference. The branch split was declared in advance as sparse branch \(f<0.25\), dense branch \(f\ge0.25\), with sensitivities at thresholds 0.15/0.20/0.30/0.35 reported. Diagnostics stated honestly: at \(N=128\) the branch-interface swap acceptance is only 0.002–0.005 and mixed runs make 0 round trips (a first-order-like jump that PT itself cannot cross), so \(\Delta F\) comes from interface location plus branch integration, not tunnelling counts. The error comes mainly from locating \(\mu^*\): at \(N=128\), a \(\pm0.005\) uncertainty in \(\mu^*\) corresponds to \(\Delta F\) of about \(\pm25\) (Stage 2) to \(\pm30\) (Stage 3). Relative to the measured scale of hundreds, the sign and order-of-magnitude verdicts are unaffected; no claim is made for the exact value of \(\Delta F\).

## 3. Results of the four rounds

### 3.1 Round 1 pilot: two finite-size regions located, \(N=128\) undetermined

**What was asked.** In the \(N=64\) parameter scan (107 point runs, 103 parameter points: BDG2/BDG4/link-only landmarks, random directions, the all-negative coefficient family, etc., dual initialization), is there an equilibrated manifoldlike typical region?

**Key numbers.** The landmarks and random directions all fail: the entropy phase is a bipartite-type structure of height \(\approx2\) and \(f\approx0.25\), the BDG action phase is dense layered/near-total-order; random directions have score \(\approx3.0\)–\(3.5\) and pass rate 0. 19 runs meet the equilibration criterion, and the strict pass rate at all points is \(\le3\%\). Two equilibrated regions are located:

- **Near-four-dimensional region** (found target-aware): e.g. \(c=(-1.05,-0.35,-0.35,-0.35)\), dual initialization \(f=0.137/0.136\), \(d_{\rm MM}=3.62/3.64\), height 3.5, link fraction 0.83/0.85, score 1.32, pass rate about 0.01. The dimension is systematically low by about 0.5 and \(f\) high by about 50% — a region between three and four dimensions. Scaling the coefficients along the same direction by \(\times1.85\)–\(2\) immediately replaces equilibration with hysteresis; the basin sits tight against a first-order-like boundary and is narrow.
- **Near-three-dimensional basin** (target-blind signal): \(c=(-1.0,-0.2,0.2,-0.2)\), \(f=0.234\), \(d_{\rm MM}=2.98\), \(d_{\rm int}=3.08\), link fraction 0.47, panel distance 0.61 to the three-dimensional calibration, the cleanest equilibrated manifoldlike basin of the whole round — but it is three-dimensional.

The empty branch under a strong link penalty can give a "fake four-dimensional" \(d_{\rm MM}\approx4.49\), exposed by \(d_{\rm int}=1.73\) and the chain branch's \(f=0.657\). \(N=128\) rechecks (original coefficients and \(\times1/2\), \(\times3/4\) scalings) are strongly hysteretic: empty branch \(f\approx0.13\)–\(0.20\), chain branch \(f\approx0.37\)–\(0.69\), no drift and no tunnelling in 800k steps. **Without equilibration there is no typicality conclusion**: which branch dominates and with what weight is unknown.

**Mechanism.** Mixing time is the number-one limitation; it is also already visible that under all-negative coefficients the action strength relative to entropy grows with \(N\) (interval counts with no BDG-style cancellation). This round's verdict: mainly H1, with an H3 signal; H2 does not hold; H0 cannot be excluded.

### 3.2 Stage 2 PT: sparse-branch weight collapses exponentially

**What was asked.** What is the equilibrium weight of the above two regions' sparse branches at \(N=128\)?

**Key numbers.**

| Direction | \(N\) | \(\mu^*\) | \(\Delta F=F_{\rm sparse}-F_{\rm dense}\) | Sparse-branch weight | \(P_N\) |
|---|---:|---:|---:|---:|---:|
| Near-4D \(c=(-1.05,-0.35,-0.35,-0.35)\) | 64 | \(\approx+0.07\) | \(\approx-39\) (range \(-31\)…\(-47\)) | \(\approx1\) | 0.025 |
| Same | 128 | \(\approx-0.0825\) | \(\approx+420\) (range \(+408\)…\(+457\)) | \(\sim e^{-420}\) | \(\approx0\) |
| Near-3D \(c=(-1.0,-0.2,0.2,-0.2)\) | 64 | No branch separation (single phase) | Order \(\lesssim\) a few | — | d3: 0.975 |
| Same | 128 | \(\approx-0.125\) | \(\approx+450\) (range \(+391\)…\(+483\)) | \(\sim e^{-450}\) | \(\approx0\) |
| Both directions \(c\propto1/N\) (\(c/2\) at \(N=128\)) | 128 | \(\approx-0.025\) | \(+55\) (near-4D) / \(+40\) (near-3D) | \(\ll1\) | \(\approx0\) |

The \(N=128\) equilibrium typical configuration is the dense branch (near-4D direction: \(f=0.77\), \(d_{\rm MM}=1.40\), height 27.9); the sparse branch's conditional observables (\(f=0.122\), \(d_{\rm MM}=3.76\)) still "look" manifoldlike, but a weight of \(e^{-420}\) means it is not a typical phase — exactly what the "conditional observables do not masquerade as a typical phase" discipline is for. The near-three-dimensional basin is a genuinely equilibrated single phase at \(N=64\) (dual-initialization TI 356.7 vs 356.9, in complete agreement) and likewise collapses at \(N=128\), with the sparse branch's dimension drifting up (\(d_{\rm MM}=3.47\)) so that it is not even three-dimensional-like any more. \(c\propto1/N\) scaling does not rescue it: the critical scaling \(\lambda_c(N)\) falls faster than \(64/N\) (\(\lambda_c>1\) at \(N=64\), \(\lambda_c<0.5\) at \(N=128\)). \(\Delta F\) per element goes from \(-0.6\) to \(+3.3\).

**Mechanism.** All-negative coefficients penalize the sparse branch's total interval count (\(\sim N^2\)); the dense branch, with interval count \(\sim N\), escapes the penalty; the larger \(N\), the worse the accounting. This is not poor sampling mixing; the free energy really flips. Updated verdict: H1/H3 hold only at finite size, H2 does not hold, and H0 is significantly strengthened for constant \(c\) and \(c\propto1/N\).

### 3.3 Stage 3 BDG cancelling family: avoids the \(N^2\) penalty, loses to entropy and the dense branch

**What was asked.** Stage 2's collapse mechanism came from the absence of cancellation. BDG-style alternating-sign coefficients give \(S=O(N)\) on matched-dimension sprinklings (BDG4 at d=4 has \(S/N\approx-0.44\), near-constant over \(N=64\)…\(512\)). With the cancelling family, does a manifold phase exist?

**Theoretical predictions (measured on sprinkling/control ensembles before the scan).** The cancellation is real but only at the matched dimension; KR/layered are penalized by \(-0.125\beta N^2\) (BDG4), but the entropy phase's entropy is also \(O(N^2)\) (entropy density of order 0.1–0.17), so overcoming it needs \(\beta=O(1)\); the chain has \(S/N\approx0\) and beats the manifold branch at \(O(N)\) by about \(0.44\beta N\); BDG4 even prefers d=3 (\(S/N\approx+0.5\)–\(1.0\), higher than d=4's \(-0.44\)). To give the cancelling family its strongest chance, a linear-programming-designed direction LP1 \(=(-1,\,12.01,\,-25,\,13.51)\) was also used: alternating signs, moment cancellation \(c\cdot v_4=0\) against the d=4 proportion vector, suppression of all non-d4 control ensembles, flipping the manifold–chain \(S/N\) difference on paper from \(-0.46\) to about \(+0.45\).

**Key numbers.** At \(N=64\), 74 parameter points were scanned (BDG2 \(\beta=0.01\)–\(0.60\), BDG4 \(\beta=0.003\)–\(0.20\), BDG-coefficient \(\pm20\)–\(30\%\) perturbations, alternating geometric family \(c=(-a,ar,-ar^2,ar^3)\) with \(r=1\)–\(4\), LP-designed directions and interpolations), dual initialization, **strict pass rate 0 everywhere**; only 3 points equilibrate, all entropy-phase deformations (\(f\approx0.3\), \(d_{\rm MM}\approx2.7\)), with best score\(_{d4}\approx2.82\) (pass line 1.5; compare Round 1's best equilibrated all-negative point at 1.32). In every direction the empty-branch \(f\) rises monotonically with coupling, 0.25→0.38, never moving toward the manifoldlike \(f\approx0.1\) — positive \(c_2\) rewards \(N_2\) and pushes typical configurations denser. Neither the target-aware (LP) nor the target-blind line has a manifold basin, not even a three-dimensional one.

\(N=128\) μ-umbrella measurements at representative points (interface swap rate 0.004–0.005, mixed round trips 0, error of order \(\pm30\)): \(\Delta F\approx+290\) for BDG4 \(\beta=0.04\), \(\Delta F\approx+429\) for LP1 \(\beta=0.04\), and \(\Delta F\approx+73\)…\(+165\) (threshold-dependent) at the BDG2-perturbation equilibrated point; \(P_{128}=0\). More importantly, **the sparse branch itself is non-manifoldlike** (\(f\approx0.24\), \(d_{\rm MM}\approx2.9\), score\(_{d4}\approx2.9\)), and even with μ penalized strongly to \(-0.30\) the fraction with \(f<0.15\) remains identically 0.

**Mechanism.** At weak coupling the entropy phase wins, at strong coupling the dense branch wins, and there is no manifold window in between; manifoldlike configurations do not even form a metastable branch in this family — it is not merely that they lose on weight. The two failure mechanisms differ: the all-negative family loses to the \(N^2\) penalty, the cancelling family to the two-sided pincer. Verdict: H2 fails for the third time, H1/H3 gain nothing new, and H0's coverage extends to the cancelling family.

### 3.4 Stage 4 conditional ensemble: the root cause is configuration counting

**What was asked.** The first three rounds asked whether "dynamics itself chooses the manifold". This round asks something more basic: forcibly pin \(f\) to the four-dimensional sprinkling value \(\approx0.09\), leave everything else completely free (uniform measure) — what is the conditional typical configuration? The criteria were preregistered before the formal runs. Two implementations cross-check each other: \(\mu\)-umbrella PT + MBAR reweighting (ESS only 3–23, below the predeclared threshold, used only as a check) and hard-window constrained sampling (the main result; the target is exactly the uniform distribution on the window, detailed balance preserved); KR/sprinkling/random-DAG triple initialization converges to indistinguishable distributions (score-median differences \(\le0.09\)).

**Key numbers.** Pinning \(f\) itself requires an \(O(1)\) relation-penalty coupling \(\mu^*\approx-1.48\) (\(N=64\)), \(-1.49\) (\(N=128\)), not decaying with \(N\); under the uniform ensemble the probability of \(f\approx0.09\) is \(e^{-O(N^2)}\) (rough estimate \(-\ln P\approx225\) at \(N=64\), \(\approx850\pm50\) at \(N=128\), about 0.10–0.11 per pair of elements). Conditional typical configurations (hard window \(f\in[0.08,0.10]\); the micro-window is almost identical):

| \(N\) | Height (d4 calibration) | link fraction (calibration) | \(d_{\rm int}\) | score\(_{d4}\) median | Strict passes |
|---:|---:|---:|---|---:|---:|
| 64 | \(2.59\pm0.49\) (4.2) | 0.990 (0.757) | Undefined (0% of snapshots finite) | 1.97 | 0 |
| 128 | \(\approx2.0\) (5.1) | 1.000 (0.651) | Undefined (0% of snapshots finite) | 3.8 | 0 |

In total, none of 9600 snapshots passes strictly; \(d_{\rm MM}\approx4.0\) is faked by the pinning of \(f\), while height/link fraction/width (\(\approx0.51\) vs calibration 0.358)/interval structure all expose a KR bipartite structure, almost coinciding with the same-\(f\) KR control (\(N=128\) score 3.8 vs 3.79). The trend **drifts away** with \(N\): score median 1.97→3.8. Even starting from a genuine four-dimensional sprinkling, the system collapses back to KR within burn-in — manifoldlike configurations do not even form a metastable basin in the same-\(f\) configuration space. The prior subjective estimate (15%–25% probability that the conditional typical configuration is manifoldlike) failed, recorded as such.

**Mechanism.** The pin-\(f\)-only mechanism is essentially closed off; the problem is not that the dynamics was not found, but that naturally labelled counting itself is not on the manifold's side: at the same \(f\), entropy-type configurations exponentially overwhelm manifoldlike ones. Any action would have to discriminate the manifold among same-\(f\) configurations and overcome an \(O(N^2)\) entropy difference — the first three rounds have essentially excluded linear combinations of interval abundances being able to do this.

## 4. Synthesis verdict

| Hypothesis | Final status | Basis |
|---|---|---|
| **H0** No stable manifold phase | **Significantly strengthened** (within the explored range) | All-negative family (constant \(c\) and \(c\propto1/N\)), BDG directions and \(\pm30\%\) perturbations, alternating geometric family, LP moment-cancelling designed direction: at \(N=128\) the sparse-branch \(\Delta F\) is positive and of order hundreds, or the pass rate is 0; the conditional ensemble shows the root cause is in the counting |
| **H1** Finite-size candidate basin | **Holds, characterized** | The \(N=64\) near-four-dimensional equilibrated region (score 1.32) genuinely exists, but \(\Delta F\) flips from \(-39\) to \(+420\); it is a finite-size effect, not a precursor of a continuum phase |
| **H2** Candidate four-dimensional manifold phase | **Does not hold** | In four rounds, no equilibrated typical configuration passes the strict screening and persists with \(N\); \(P_{128}\approx0\) everywhere |
| **H3** Non-four-dimensional stable phase | **Downgraded to a finite-size phenomenon** | The near-three-dimensional basin is equilibrated and clean at \(N=64\) (panel distance 0.61) and has weight \(\sim e^{-450}\) at \(N=128\); the cancelling family adds not even a three-dimensional basin |

One-sentence synthesis verdict: **within the explored subspace of the naturally labelled measure, the Euclideanized equilibrium ensemble and \(N_1\)…\(N_4\) linear actions, four-dimensional (and three-dimensional) manifoldlike configurations are not, and do not come close to becoming, a stable typical phase; their equilibrium weight collapses exponentially with \(N\), and configuration counting at the same ordering fraction is itself dominated by the KR entropy structure.**

Summary of key numbers from the four rounds:

| Round | Core quantity | \(N=64\) | \(N=128\) |
|---|---|---|---|
| 1 Pilot | Best equilibrated score / pass rate | 1.32 / \(\le0.03\) | Not equilibrated (hysteresis) |
| 2 PT (near-4D) | \(\Delta F\) / \(P_N\) | \(-39\) / 0.025 | \(+420\) / \(\approx0\) |
| 2 PT (near-3D) | \(\Delta F\) / \(P_N\)(d3) | Single phase / 0.975 | \(+450\) / \(\approx0\) |
| 2 PT (\(c\propto1/N\)) | \(\Delta F\) | — | \(+55\) / \(+40\) |
| 3 BDG cancelling | Pass rate; \(\Delta F\) | 0 at all 74 points | \(+290\) (BDG4) / \(+429\) (LP1) |
| 4 Conditional ensemble \(f\approx0.09\) | score median / passes | 1.97 / 0 | 3.8 / 0 (0/9600 in total) |

## 5. What this negative result excludes, and what it does not

**Excluded** (naturally labelled measure, Euclideanized ensemble, \(N\le128\)):

- A stable manifold phase in the all-negative coefficient family (including the near-four-dimensional and near-three-dimensional directions) under both constant \(c\) and \(c\propto1/N\) scaling;
- The BDG2 direction \(\beta\in[0.01,0.60]\), BDG4 direction \(\beta\in[0.003,0.20]\), sign-preserving \(\pm30\%\) perturbation neighbourhoods of the BDG coefficients, alternating geometric family \(r\in[1,4]\), the LP-designed moment-cancelling-plus-competition-suppressing direction \(\beta\in[0.01,0.15]\) and the BDG4–LP1 interpolation;
- "Pin \(f\) only" mechanisms (relation-count chemical potential, \(f\) constraint): pinning \(f\) correctly yields a KR structure;
- Ways of claiming four-dimensionality based on a single dimension estimator (\(d_{\rm MM}\)): both random DAGs and same-\(f\) KR structures can fake it.

**Not excluded** (with reasons, item by item):

1. **The \(\beta=O(1)\) strong-coupling corner.** Rough theory estimates put the entropy phase being overcome at BDG4 \(\beta\gtrsim1\) (BDG2 \(\beta\gtrsim0.7\)), but single-chain acceptance has already collapsed in that region (0.27/0.00 at \(\beta=0.2\)); an equilibration verdict needs dedicated PT measurement, which this project did not do. The prediction is that the chain's \(O(N)\) advantage takes over and the result is negative, but that is a prediction, not a measurement — sampling-inaccessible is not the same as excluded.
2. **Long-interval terms containing \(N_{5+}\), or non-interval actions.** This project's action contains only \(N_1\)…\(N_4\) linear combinations. Whether long-interval terms change the competitive landscape is untested; non-interval terms (e.g. explicit height/width penalties) conceptually move toward "adding structure" and sit at a different explanatory level from pure interval-abundance dynamics.
3. **The unlabelled measure.** All results are under the naturally labelled measure. A large part of the KR entropy advantage comes from label counting; the unlabelled isomorphism-class measure directly changes configuration weights and is the only lever that directly removes the entropy phase's foundation — the Round 4 result if anything raises its relative importance. It is not excluded because of implementation cost (automorphism-group reweighting) and unknown magnitude: what must be flipped is an entropy difference of about 0.1 per pair of elements, and whether the reweighting factor is large enough needs estimating first.
4. **CDT-style layer restriction.** Forcibly adding global layered structure (fixed layer-width profile, etc.) has been shown in a neighbouring field (causal dynamical triangulations) to grow four-dimensional spacetime; this project did not test it. Round 4's "free configuration space does not produce manifolds" is precisely the argument for adding structure. The cost is putting part of the answer into the rules, discounting explanatory power.
5. **Growth dynamics.** The typical products of element-by-element growth rules (sequential growth, transitive-percolation-like) can differ from equilibrium typical configurations; this project tested only the equilibrium ensemble. A growth rule would need selection effects of order \(O(N^2)\) to counter the counting suppression measured in Round 4; untested.
6. **Lorentzian quantum summation.** Weights \(e^{iS}\) suppress the entropy phase by interference cancellation, conceptually the most orthodox route; the numerical sign problem puts it entirely out of this project's reach. Euclideanized conclusions are not extrapolated to it.
7. **Stronger coefficient scaling \(c(N)\).** Only constant and \(c\propto1/N\) were tested; the full scaling of the critical scaling \(\lambda_c(N)\) is unmeasured (known to fall faster than \(64/N\)). If \(\lambda_c\to0\) faster than any power law, the screening route within this family closes; this project did not decide that point.
8. **New phenomena at \(N>128\).** All trends (\(\Delta F\) sign, score drift) move away from the manifold with \(N\), so \(N=256\) is not worth running before a candidate is found; but strictly speaking large \(N\) is untested, and the conclusion's \(N\) range is \(N\le128\) plus trend extrapolation.

Updated subjective probabilities (estimates, not statistics, recorded for reference): CDT layering 40%–50%, unlabelled measure 20%–30%, growth dynamics 10%–20%, \(N_{5+}\) actions downgraded; further action screening in the naturally labelled equilibrium ensemble has low expected value. The project closes here by aily's decision.

## 6. Implications for the main paper

The main paper ("Target-Blind Continuum Emergence in Causal Set Quantum Gravity", under review at EPJ Plus, EPJP-D-26-09505) proposes a target-blind protocol: the discovery stage does not presuppose \(d=4\) and does not screen by the Einstein equations, calibration and negative controls come first, discovery/held-out/robustness observables have divided roles, embedding is only post-hoc validation, and continuum emergence is characterized by the surviving-ensemble fraction \(f_{\rm cont}(N)\) (the strong result being \(f_{\rm cont}(N)\to f_*>0\)). This project is one actual execution of that protocol, with three lessons:

1. **Quantities of the \(f_{\rm cont}\) type must measure weights, not look at conditional observables.** Round 1's sparse-branch conditional observables still "look" manifoldlike at \(N=128\) (\(d_{\rm MM}=3.76\)); reporting only conditional averages would give a wrongly optimistic conclusion, whereas the free-energy difference \(\Delta F\approx+420\) shows its weight is \(e^{-420}\). The operationalization of "surviving fraction" in the protocol must include branch-weight measurement (umbrella/PT-type methods); occupancy averages are meaningless in the presence of hysteresis.
2. **Equilibration criteria and branch-interface diagnostics are the protocol's load-bearing wall.** \(\lambda\)-PT has round trips yet does not cross branches, and interface swap rates are 0.002–0.005 — "PT was run" is not "it equilibrated". The protocol's candidate-retention rules in a formal \(N=256\) execution (not yet completed under the corrected kernel) should preregister equally strict equilibration standards: dual-initialization consistency, interface swap rates, and the round-trip versus branch-crossing distinction.
3. **The negative result is consistent with the protocol's expectations and reinforces its necessity.** The protocol already lists "no stable manifold phase" as a falsifiable possible outcome; this project supplies mechanism-level evidence for that outcome at the level of an action family (\(N^2\) penalty, entropy–dense pincer, counting dominance) and marks what new ingredient each unexcluded exit (measure, structure, growth, Lorentzian) would require. This makes the main paper discussion's localization of "the chain breaks at the first link" more specific: the break point is not screener or sampler correctness, but configuration counting and measure choice.

Note the boundary at the same time: this project's conclusions do not change the content of the main paper's submitted version, nor do they constitute a refutation of the causal-set programme itself — what is excluded is one specific dynamical implementation corner (naturally labelled, Euclideanized, \(N_1\)…\(N_4\) linear actions), while the programme's other implementations (unlabelled measure, growth dynamics, Lorentzian summation) are exactly the bulk of the not-excluded list.

## 7. Index of data and code locations

All material was originally under an internal working directory (historical internal path) and is now public in this repository under scripts/, summary/ and reports/; the sampling and analysis code is this project's independent implementation and used no cloned-repository content; the main paper and the game were not modified, nothing was submitted/pushed, and no one was contacted.

| Material | Location |
|---|---|
| Research proposal | `files/causal-set-screening-dynamics-research-proposal-2026-12-24.md` |
| Round 1 pilot report | `files/causal-set-screening-pilot-report-2026-12-24.md` |
| Stage 2 PT report | `files/causal-set-screening-pt-report-2026-12-24.md` |
| Stage 3 BDG cancelling report | `files/causal-set-screening-bdg-report-2026-12-24.md` |
| Stage 4 conditional-ensemble report | `files/causal-set-screening-conditional-report-2026-12-24.md` |
| This synthesis report | `files/causal-set-screening-negative-result-2026-12-24.md` |
| Round 1 code/data (about 55 MB) | `<historical internal path>/hidden_files/screening-pilot-2026-12-24/` (`screen_sampler.c`, `pilot.py`, `data/`) |
| Stage 2 code/data (about 6 MB) | `<historical internal path>/hidden_files/screening-pilot-2026-12-24/pt-stage2/` (`pt_sampler.c`, `analyze_pt.py`, `analyze_mu.py`) |
| Stage 3 code/data (about 30 MB) | `<historical internal path>/hidden_files/screening-pilot-2026-12-24/bdg-stage3/` (`theory.py`, `lp_design.py`, `scan3.py`, `analyze_mu3.py`) |
| Stage 4 code/data (about 190 MB) | `<historical internal path>/hidden_files/screening-pilot-2026-12-24/conditional-stage4/` (`PREREGISTERED_CRITERIA.md`, `pt_sampler_cond.c`, `analyze_cond.py`) |

Note on numerical consistency: each round's calibration set was sampled independently, so four-dimensional sprinkling calibration quantities differ slightly between rounds (e.g. \(N=128\) height 5.0 vs 5.1, link fraction 0.660 vs 0.651); this report retains each round's original values when citing them; BDG4's \(S/N\approx-0.44\) at d=4 (mean over the \(N\) scan) and the \(-0.46\) in the LP comparison (\(N=128\) estimate) are different estimates of the same quantity. All differences are far smaller than the scale of the conclusions and do not affect the verdicts.

---

**Overall assessment:** aily's screening idea asked the question all the way down. Over four rounds, screening dynamics could localize manifoldlike regions (Round 1), measure their finite-size nature (Stage 2), exclude the cancelling family (Stage 3), and finally localize the root cause — configuration counting itself (Stage 4). This is not "the dynamics was not found"; it is "in this measure and ensemble, configuration space is not on the manifold's side". The negative result is hereby complete, self-consistent and citable; the unexcluded exits are marked item by item, for a future decision on whether to reopen.

---

**Correction, evening of 2026-12-24 (found in the BDG phase-diagram round)**: the μ-umbrella occupancy method for locating μ* has been falsified — the short-run / long-run / Stage 3 ΔF values contradict one another (BDG4 β=0.04, N=128: +32 / −17 / +290, sign-unstable), and the interface is pinned by initialization parity. All μ-umbrella ΔF values in this report and in the Stage 2 and Stage 3 reports (+420, +450, +290, +429, etc.) should therefore be downgraded to qualitative indications and no longer cited as quantitative values. The qualitative conclusions (sparse/manifoldlike-branch weight collapses with N; the dense branch is strong) remain supported by dual-initialization hysteresis, branch structure, Δ⟨S⟩ and the N²-penalty mechanism; conclusions not depending on ΔF, such as the identically zero strict pass rates and the conditional ensemble's KR structure, are unaffected. See §4 of the BDG phase-diagram report.
