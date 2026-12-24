# From Screening Configurations to Screening Dynamics

## From Screening Configurations to Screening Dynamics: Research Proposal

## English Abstract

Proposal for inverse-search screening of generalized causal-set actions: instead of selecting rare manifoldlike configurations, search action-parameter space for a finite-width basin where manifoldlike configurations are typical and remain so as $N$ grows, under a target-blind protocol with held-out observables.

## An inverse-problem search for a four-dimensional manifold phase in causal sets

**English working title:** *From Screening Configurations to Screening Dynamics: An Inverse Search for a Four-Dimensional Manifoldlike Phase in Causal Set Theory*

**Status:** Research proposal draft, 2026-12-24  
**Idea:** aily  
**Compiled by:** Nyx  
**Positioning:** An execution extension of the existing protocol of the main paper "Target-Blind Continuum Emergence in Causal Set Quantum Gravity"; it does not change the submitted manuscript and does not presuppose any conclusion. The main paper already prescribes target-blind discovery, observable calibration and negative controls, the discovery/withheld/robustness division of observables, embedding as validation only, the surviving-ensemble fraction, phase diagnostics, coarse-graining/RG, universality, Lorentzian extension, and held-out Einstein-dynamics tests. What this proposal adds is only to implement "screening" as an inverse search over generalized-action parameters, judging candidate phases by typicality, basin width and finite-size scaling.

---

## Abstract

If no natural causal-set dynamics can currently be found whose typical configurations automatically become effective four-dimensional spacetime, can one instead first screen out the causal sets that "look like four-dimensional spacetime"?

This proposal's answer: **screening is possible, but screening individual configurations is not enough.** If four-dimensional-like configurations are extremely rare in the original ensemble, screening is just conditioning or anthropic selection and does not explain why dynamics would produce them. The question with genuine scientific content is:

> Does there exist a simple action or dynamical parameter region in which four-dimensional manifoldlike configurations go from rare exceptions to typical configurations, with that typicality persisting as the system size grows?

This project therefore does not take "finding a few causal sets with \(d_{\rm MM}\approx4\)" as success, but rewrites the problem as an **inverse dynamics problem**: search generalized-action parameters so that the typical phase has multi-scale-consistent manifoldlike intrinsic observables; then validate with observables not involved in the search, finite-size scaling and coarse-graining stability. The project sets up two routes in parallel, target-aware (an engineering search explicitly targeting four dimensions) and target-blind (first discovering intrinsic phase basins, identifying the dimension afterwards); only the latter, or the former passing strict held-out validation, could support an "emergence" interpretation.

---

## 1. Problem and core distinctions

### 1.1 Screening configurations: easy, but weak in explanatory power

Given a base ensemble \(\mu_0(C)\) and a screening condition \(A\), one can always define the conditional ensemble

\[
\mu_A(C)=\mu_0(C\mid C\in A).
\]

As long as \(A\) is nonempty, four-dimensional-like causal sets can be "screened out". But this does not answer:

1. How small is \(P_{\mu_0}(A)\)?
2. As the number of elements \(N\) grows, does it stay finite, decay as a power law, or decay exponentially?
3. Are the screened-out configurations merely faking some dimension estimator by finite-size accident?
4. Does a simple dynamics exist that makes these configurations typical?

The causal-set sample space is entropically dominated by non-manifold structures such as Kleitman–Rothschild-type three-layer posets; the literature explicitly notes that dynamics must not only suppress non-continuum-like configurations but also make \(d=4\) dominate in the classical limit. See Cunningham and Surya's discussion of dimensionally restricted causal set dynamics: [arXiv:1908.11647](https://arxiv.org/abs/1908.11647).

Screening configurations can therefore serve as a diagnostic tool, but cannot by itself serve as a dynamical explanation.

### 1.2 Screening dynamics: this project's main question

What this project searches is not an individual \(C\) but action parameters \(\theta\). The success criterion is not "a configuration passing the screening exists", but that

\[
P_N(\theta)
=
\Pr_{C\sim\pi_{N,\theta}}
\left[C\text{ passes the multi-scale manifoldlike screening}\right]
\]

does not collapse as \(N\) grows, and the optimal parameter region does not drift indefinitely with \(N\) or shrink to a measure-zero fine-tuned point.

This turns the problem from "looking for a needle in a haystack" into "looking for a phase".

### 1.3 Two routes

**Route A: target-aware inverse design.**  
Explicitly use the intrinsic observables of four-dimensional sprinklings as the target and search action parameters. Its value is engineering and exploratory: quickly judging whether candidate regions exist in parameter space. Its drawback is that it may write the answer into the objective function, so it cannot directly claim to have discovered natural emergence.

**Route B: target-blind phase discovery.**  
Scan action parameters recording only intrinsic observables, without specifying four dimensions at the search stage; first look for stable phase basins, bimodal structures, susceptibility peaks and scaling-consistent regions in parameter space, and only afterwards identify each basin's effective dimension. Route B is consistent with the main paper's target-blind discipline and is the route this project hopes will ultimately support strong conclusions.

The two routes may share code and data, but their conclusion levels must be reported separately.

---

## 2. Research question and hypotheses

### Main question

In the generalized causal-set action family formed by linear combinations of interval abundances, does there exist a simple, finite-width parameter region in which typical configurations consistently appear as four-dimensional manifoldlike structures across multiple scales and remain typical as \(N\) grows?

### Falsifiable hypotheses

**H0: No stable manifold phase exists.**  
Within the explored action family and parameter range, four-dimensional-like configurations remain only a rare tail; \(P_N\) decays rapidly with \(N\), or the candidate parameters keep drifting with \(N\).

**H1: A finite-size candidate basin exists, but it is not a continuum phase.**  
Four-dimensional-like typical configurations can be found at small \(N\), but as \(N\) increases the dimension estimators separate from one another, coarse-graining is unstable, or held-out observables fail.

**H2: A candidate manifold phase exists.**  
There is a finite-width parameter region in which \(P_N\) stays \(O(1)\), multi-scale dimension estimates agree, the parameter flow converges with \(N\) or forms an interpretable RG trajectory, and held-out observables pass.

**H3: A non-four-dimensional stable continuum-like phase exists.**  
The target-blind scan discovers a stable basin, but it is afterwards identified as two-dimensional, three-dimensional, a nonlocal continuum, or some other structure. This is equally a valid scientific result and must not be hidden for not being four-dimensional.

---

## 3. Model definition

### 3.1 State space and measure

Stage 1 follows the main paper's setup:

- States are posets \(C\) on \(N\) naturally labelled elements;
- The base measure is the uniform measure on naturally labelled posets;
- The corrected addable/remove-cover MCMC kernel is used;
- All conclusions are explicitly restricted to that measure, action family, system sizes and sampling method.

The naturally labelled measure is not equivalent to unlabelled isomorphism-class counting. Measure-sensitivity checks must follow; a phase under one measure must not be directly proclaimed a universal conclusion.

### 3.2 Generalized action family

Following the main paper's notation: \(N_k(C)\) denotes the number of relations with exactly \(k-1\) elements in their interior, so \(N_1\) is the number of links. Known actions include

\[
S_{\rm BDG}^{(2)}=N-2N_1+4N_2-2N_3,
\]

\[
S_{\rm BDG}^{(4)}=N-N_1+9N_2-16N_3+8N_4.
\]

The BDG action is related in the sprinkling continuum limit to the Einstein–Hilbert action and boundary terms; see [On the continuum limit of Benincasa–Dowker–Glaser causal set action](https://arxiv.org/html/2007.13192). This project does not presuppose that the BDG coefficients are necessarily correct, but treats them as landmarks in parameter space.

Define a generalized action direction

\[
S_\theta(C)=\sum_{k=1}^{K}\theta_k N_k(C),
\qquad \|\theta\|_2=1,
\]

and the Euclideanized statistical weight

\[
\pi_{N,\beta,\theta}(C)
\propto
\exp\left[\beta S_\theta(C)\right].
\]

Here \(\theta\) denotes the action direction and \(\beta\) the strength. At fixed \(N\), a constant term proportional to \(N\) does not affect the distribution, so \(\theta_0N\) is not searched separately.

Stage 1 takes \(K=3\), Stage 2 takes \(K=4\), extending to \(K=5\) if necessary. The fewer the parameters, the easier it is to judge whether a candidate action is simple; if only an extremely narrow region of a high-dimensional parameter space works, overfitting or fine-tuning should be suspected first.

### 3.3 Sign and physical-interpretation boundaries

This project first studies phase structure in the Euclideanized statistical ensemble. It cannot automatically be equated with dynamical conclusions for the Lorentzian path integral

\[
\sum_C e^{iS(C)/\hbar}.
\]

Any candidate phase must be explicitly labelled a "candidate manifold phase in the Euclideanized ensemble", with the relations among analytic continuation, the quantum measure and Lorentzian dynamics discussed afterwards.

---

## 4. The screener: not just one dimension number

### 4.1 Why a single estimator is not enough

The Myrheim–Meyer dimension and the midpoint scaling dimension are both standard intrinsic estimators in the causal-set literature; see Carlip's review [Dimension and Dimensional Reduction in Quantum Gravity](https://arxiv.org/pdf/arXiv:1705.05417.pdf). But a single estimator can be faked by non-manifold structures.

In an internal small calibration on 2026-12-24, at \(N=256\):

| Ensemble | ordering fraction | \(d_{\rm MM}\) | Interval dimension | Height | link fraction |
|---|---:|---:|---:|---:|---:|
| Four-dimensional sprinkling, 12 samples | \(0.092\pm0.008\) | \(4.103\pm0.105\) | \(4.095\pm0.199\) | \(6.25\pm0.60\) | \(0.565\pm0.028\) |
| Tuned random DAG, 8 samples | \(0.099\pm0.014\) | \(4.023\pm0.174\) | \(2.303\pm0.086\) | \(10.88\pm1.05\) | \(0.170\pm0.023\) |

A random DAG can fake the global \(d_{\rm MM}\approx4\) but cannot simultaneously fake the interval dimension, height and link fraction. These numbers are only proposal calibration, not formal research results; formal work must preregister sample sizes, seeds, thresholds and uncertainty-calculation methods.

### 4.2 Search-stage observable vector

For each configuration, compute an intrinsic, relabelling-invariant observable vector \(O(C)\), including at least:

1. ordering fraction \(f_{\rm ord}\);
2. global Myrheim–Meyer dimension \(d_{\rm MM}\);
3. interval dimension \(d_{\rm int}(m_{\min})\) at several interval-size thresholds;
4. midpoint scaling dimension \(d_{\rm mid}\);
5. height \(h\), Mirsky rank width \(w\), and \(h/w\);
6. interval-abundance proportions \(a_0,a_1,a_2,a_3\) and normalized interval moments;
7. nonlocal diagnostic \(C_{\rm NL}=f_{\rm long}-f_{\rm ord}\);
8. rank-band heterogeneity;
9. degree heterogeneity;
10. observable drift after random thinning to \(p=1/2\), \(1/4\).

Screening should not use hard thresholds only. It is recommended to report simultaneously:

- the distribution of each observable, not just its mean;
- consistency among the several dimension estimators;
- how observables vary with interval size and \(N\);
- the pass rate \(P_N\) and its confidence interval;
- the free-energy cost of conditional screening, \(-\log P_N\), and its scaling with \(N\) and \(N^2\).

### 4.3 Held-out observables

The following observables take no part in the parameter search and are used for validation only after a candidate region is frozen:

1. spectral dimension or causal spectral dimension;
2. the causal-set propagator or d'Alembertian response to test fields;
3. BDG action density and its response to curvature-like perturbations;
4. the effective parameter flow before and after coarse-graining;
5. universality under different microscopic-action perturbations;
6. faithful-embedding diagnostics, allowed only at the final stage.

This avoids the circular argument of "defining the screener by four-dimensionality, then announcing that four-dimensionality was screened out".

---

## 5. Search methods

### 5.1 Stage 0: calibration and negative controls

Before searching dynamics, freeze the screener and calibrate the following ensembles:

- Minkowski sprinklings at \(d=2,3,4,5\);
- Kleitman–Rothschild-type three-layer posets;
- balanced and unbalanced layered posets;
- random DAGs that can fake \(d_{\rm MM}\);
- destruction controls obtained by randomly rewiring four-dimensional sprinklings;
- chains, antichains and near-total-order structures.

The goal is not merely to let the screener "recognize four dimensions", but to measure its false positives, false negatives, and each observable's natural fluctuations at finite \(N\).

### 5.2 Stage 1: low-dimensional parameter scan

First scan interpretable low-dimensional subspaces:

1. interpolations among BDG2, BDG4 and the link action;
2. one-dimensional scans of \(\beta\);
3. a coarse grid or random directions on the \(K=3\) parameter sphere;
4. several initializations at each parameter point, such as the empty set, total order and random structures.

Record in the phase diagram:

- \(P_N(\beta,\theta)\);
- observable means, variances and bimodality;
- susceptibility-type fluctuation peaks;
- initialization dependence;
- autocorrelation times and effective sample size ESS.

The goal of this stage is to find basins, not to rush to optimize a single point.

### 5.3 Stage 2: inverse-problem optimization

For the target-aware route, the objective can be written as a multi-objective function:

\[
\mathcal{L}(\beta,\theta)
=
D_{\rm panel}
+\lambda_{\rm simple}\mathcal{R}(\theta)
+\lambda_{\rm mix}\mathcal{M}(\beta,\theta)
-\lambda_{\rm typ}\log P_N(\beta,\theta),
\]

where:

- \(D_{\rm panel}\) measures the distance between typical observables and the four-dimensional calibration distribution;
- \(\mathcal{R}(\theta)\) penalizes parameter complexity and extremely narrow basins;
- \(\mathcal{M}\) penalizes non-equilibration, initialization dependence and overlong autocorrelation;
- \(-\log P_N\) rewards typicality rather than merely occasional samples.

Because the action is linear in the interval counts, the exponential-family identity gives

\[
\frac{\partial \langle O\rangle_{\beta,\theta}}
{\partial\theta_k}
=
\beta\,
\operatorname{Cov}_{\beta,\theta}(O,N_k).
\]

Gradient methods akin to Boltzmann learning / maximum-entropy inverse problems can therefore be used to update the parameters. Inverse Ising and maximum-entropy models likewise adjust couplings to match observable expectations; see [Inverse Ising inference](https://arxiv.org/html/1706.08466). But in this project, matching the moments of a four-dimensional sprinkling counts only as target-aware engineering search and cannot automatically be upgraded to evidence of emergence.

Optimization algorithms to compare:

- random search and local hill-climbing;
- Bayesian optimization;
- CMA-ES or other gradient-free optimization;
- covariance-based gradient updates;
- a multi-objective Pareto frontier, rather than compressing all objectives into one score too early.

### 5.4 Stage 3: target-blind phase discovery

On the same batch of parameter-scan data, hide the dimension labels and analyse phase structure using intrinsic observables only:

1. scale-normalize the observables;
2. look for abrupt changes, bimodality and hysteresis in observable distributions over parameter space;
3. propose candidate basins by clustering or manifold learning;
4. check whether basins recur at different \(N\), under different initializations and different random seeds;
5. only after freezing the basin definition, compute its effective dimension and compare with sprinkling calibration.

Clustering itself is not evidence. If a basin appears only under one normalization or one clustering algorithm, it should be judged an analysis artefact.

### 5.5 Stage 4: finite-size scaling

For candidate regions, study at least

\[
N=64,\;128,\;256,\;512
\]

extending to \(N=1024\) when computation allows. Core scaling quantities include:

- whether \(P_N\) stays \(O(1)\);
- how \(-\log P_N\) grows with \(N\);
- whether the candidate parameter centre \(\theta_N\) converges;
- whether the basin width shrinks with \(N\);
- whether \(d_{\rm MM}\), \(d_{\rm int}\) and \(d_{\rm mid}\) tend to agree;
- whether the height matches the scaling expected for the candidate dimension;
- whether observables persist after thinning;
- whether fluctuation peaks near the transition form a finite-size scaling collapse.

If every \(N\) requires fresh fine-tuning and the basin width rapidly tends to zero, the conclusion should be a finite-size pseudo-candidate, not a continuum phase.

### 5.6 Stage 5: held-out validation and universality

After freezing a candidate parameter region, run the held-out observables:

1. spectral dimension and propagator;
2. d'Alembertian / BDG curvature response;
3. the effective action-parameter flow after coarse-graining;
4. small perturbations of \(\theta\);
5. whether the candidate phase survives adding \(N_5\), link-only terms or other microscopic deformations;
6. whether conclusions still hold after changing the base measure or labelling convention.

Only after passing this stage can one discuss whether it approaches Einstein dynamics. The Einstein equations must not serve as a screening criterion at the search stage.

---

## 6. Sampling and equilibration control

This is the hardest numerical part of the project. The corrected kernel guarantees detailed balance for the target distribution but does not guarantee fast mixing. Near a phase transition there may be metastable states, initialization dependence and extremely long autocorrelation.

At each candidate parameter point, report at least:

- results from several initializations;
- post-burn-in time series;
- integrated autocorrelation time;
- ESS;
- acceptance rate;
- consistency among different chains;
- whether inter-phase round trips occur.

Use when necessary:

- parallel tempering (in the \(\beta\) or \(\theta\) direction);
- Wang–Landau or umbrella sampling (in the action, ordering-fraction or height direction);
- population annealing;
- histogram reweighting / MBAR, exploiting the action's linear structure in \(N_k\) to reweight between neighbouring parameters.

Reweighting may be used only when distribution overlap is sufficient; the effective sample size must be reported, and extrapolation must not masquerade as sampling.

Parameter points not meeting the equilibration standard should be marked "undetermined" and must not be included in phase-diagram conclusions just because the results look good.

---

## 7. Success, failure and stopping criteria

### 7.1 Minimum criteria for a candidate phase

A region is called a candidate manifold phase only if it simultaneously satisfies:

1. a finite-width parameter basin exists, not an isolated tuned point;
2. \(P_N\) shows no rapid decay over at least three successive \(N\);
3. at least two conceptually distinct dimension estimators agree;
4. multi-scale interval observables agree;
5. multi-initialization sampling meets the predeclared equilibration standard;
6. the structure does not immediately collapse under thinning / coarse-graining;
7. at least some held-out observables pass;
8. results are robust to small parameter perturbations and random seeds.

### 7.2 Explicit failure outcomes

Any of the following should be reported as it stands:

- four-dimensional-like configurations can be obtained only by conditional screening, with \(P_N\) decaying exponentially;
- the candidate basin disappears with \(N\) or the parameter centre keeps drifting;
- only \(d_{\rm MM}\) looks four-dimensional while other observables disagree;
- the candidate phase depends on non-equilibrated chains or a specific initialization;
- only the target-aware search finds it, with no corresponding basin in the target-blind scan;
- held-out observables show strong nonlocality or non-Einstein dynamics;
- a stable basin exists, but its dimension is not four.

A negative result still has value, because it can distinguish a "screening trick" from a "dynamical phase".

### 7.3 Stopping rules

If, within a reasonable parameter range for \(K=3,4\) and after completing the preregistered scan, there is still no finite-width basin, one should not expand parameter space indefinitely chasing a positive result. The next step is first to judge whether the failure comes from:

1. the action family being too narrow;
2. the base measure being unsuitable;
3. sampling not being equilibrated;
4. the screener being unsuitable;
5. the target phase genuinely not existing in this Euclideanized ensemble.

The action family should be extended only when a new theoretical reason can be given.

---

## 8. Relation to existing work and novelty boundaries

This project cannot claim the following ideas themselves as new:

- identifying manifoldlike causal sets with dimension estimators;
- dimensionally restricted sample spaces;
- suppression of non-manifold structures by BDG / link actions;
- studying causal-set phase transitions with MCMC;
- inferring couplings from observables by maximum-entropy or inverse-problem methods.

Existing work has already found, in two- and three-dimensional dimensionally restricted sample spaces, a phase transition between an action-dominated layered phase and an entropy-dominated manifoldlike phase. See [Cunningham & Surya, arXiv:1908.11647](https://arxiv.org/abs/1908.11647).

Among these, the target-blind discipline, the division of observables, the surviving ensemble, phase diagnostics, RG/universality, Lorentzian extension and held-out Einstein tests are already written into the main paper's protocol and are not concepts newly proposed here. This project's potential novelty lies only in the combination at the execution level:

1. not restricting the sample-space dimension in advance, but searching generalized actions in the full poset space;
2. upgrading "screening configurations" to "screening dynamical typicality";
3. doing target-aware inverse design and target-blind phase discovery simultaneously, with conclusion levels strictly distinguished;
4. judging whether a candidate phase is genuine by the finite-size scaling of \(P_N\), basin width and parameter flow;
5. using the corrected sampling kernel whose detailed balance has been formally verified, and publishing equilibration diagnostics.

Before formal writing, the literature still needs a systematic search to confirm whether an equivalent generalized-action inverse search already exists. Without that search, no claim of "first" is made.

---

## 9. Implementation plan

The times below are rough estimates, depending on sampling mixing speed and computational resources.

### Week 1: screener freezing and calibration

- Organize the existing observable panel;
- Add the midpoint dimension and multi-threshold interval dimensions;
- Complete sprinkling, KR, layered and random-DAG controls;
- Preregister screening scores, pass criteria and random seeds;
- Output calibration tables and false-positive analysis.

### Weeks 2–3: small-scale phase-diagram scan

- Scan \(\beta\) and low-dimensional \(\theta\) subspaces at \(N=64,128\);
- Compare BDG2, BDG4, the link action and interpolation directions;
- Establish equilibration diagnostics and parameter-point quality flags;
- Find candidate basins or confirm that none is evident.

### Weeks 4–6: inverse optimization and target-blind analysis

- Locally optimize candidate regions;
- Check basin width and parameter simplicity;
- Hide dimension labels and analyse phase basins;
- Compare whether target-aware and target-blind results point to the same region.

### Weeks 7–10: finite size and held-out validation

- Extend to \(N=256,512\);
- Measure \(P_N\), parameter drift and observable scaling;
- Run held-out tests such as spectral dimension, propagator or d'Alembertian;
- Analyse sensitivity to measure, initialization and microscopic perturbations.

### Weeks 11–12: summary and writing decision

- Summarize phase diagrams, scaling plots and failure regions;
- Judge whether the result belongs to H0, H1, H2 or H3;
- Decide whether to form a paper, a short report, or terminate this direction;
- Publish code, seeds, parameter tables and the list of non-equilibrated points.

---

## 10. Main risks

### 10.1 Writing the target into the screener

If the screener is trained on all observables of four-dimensional sprinklings and success is then announced with the same batch of observables, that is circular. The remedies are the target-blind route, held-out observables and cross-\(N\) validation.

### 10.2 Finite-size pseudo-phases

At small \(N\), many structures can fake a dimension. One must look at scaling, not at a pretty number at a single \(N\).

### 10.3 Non-equilibrated sampling

Near a phase transition, "the results look good but the chains have not mixed" is most likely. All candidate points must pass multi-initialization and ESS checks.

### 10.4 Parameter overfitting

The more parameters, the easier it is to fit the target at finite \(N\). Prefer low-dimensional, sparse, finite-width basins and penalize complexity.

### 10.5 Measure dependence

The naturally labelled uniform measure is not the only choice. If a candidate phase exists under only one measure, the conclusion must be explicitly restricted.

### 10.6 The gap between Euclideanization and Lorentzian dynamics

A manifold phase in the Euclideanized ensemble does not automatically prove Lorentzian quantum dynamics. The paper's wording must hold this boundary.

### 10.7 Boundary and topology effects

Finite sprinkling diamonds, global topology and boundary terms all affect observables. Different region shapes or topology settings need comparing later, to avoid mistaking boundary effects for bulk phases.

---

## 11. Expected outputs

Whether the result is positive or negative, the project should produce:

1. a public, reproducible screener and calibration dataset;
2. a phase diagram of generalized-action parameter space;
3. finite-size scaling analysis of \(P_N\), basin width and parameter drift;
4. a comparison of the target-aware and target-blind routes;
5. a complete record of non-equilibrated parameter points and failure regions;
6. an explicit verdict on a candidate phase or a negative result;
7. if the result is strong enough, an independent paper; if negative, a methodological short report or incorporation into the main paper's future work.

---

## 12. One-sentence version

> Do not ask "can four-dimensional ones be picked out of a huge pile of causal sets", but ask "is there a simple dynamics in which four-dimensional manifoldlike structure is a typical, stable phase that does not disappear as the scale grows".

The former is a screening trick; the latter is the physics question.
