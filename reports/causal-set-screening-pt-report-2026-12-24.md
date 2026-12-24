# Causal Set Screening Dynamics, Stage 2: Parallel Tempering Measurement of Free-Energy Differences and \(P_N\) Scaling

> ⚠️ **EN:** The μ-umbrella \(\Delta F\) values in this report are **superseded**: the occupancy method was falsified by later runs (sign instability at fixed parameters; the interface is pinned by initialization parity). They are retained only as an audit trail and **must not be cited quantitatively** — qualitative indication only. The qualitative conclusions rest on hysteresis, metastable-branch structure, zero strict pass rates, the KR conditional-ensemble structure, and the \(N^2\)-penalty / entropy–dense-pincer mechanisms. See the correction note in the synthesis report and §6 of the manuscript.

## Parallel Tempering and Branch Weights (Stage 2)

## English Abstract

Parallel-tempering and umbrella runs indicate that the sparse manifoldlike branch loses equilibrium weight as $N$ grows from 64 to 128, for both the near-4D and near-3D directions. Note: the quantitative $\Delta F$ values in this report were later superseded (see the correction note in the synthesis report); only the qualitative collapse conclusion stands.

**Date:** 2026-12-24
**Idea source:** aily; **execution:** Nyx
**Status:** Stage 2 complete. **Core result: the weight of the sparse manifoldlike branch collapses with N.** At N=64 the sparse-branch free energy is about 39 below the dense branch (near-4D direction); at N=128 the sparse-branch free energy is about 420 (near-4D) / about 450 (near-3D) above the dense branch, the equilibrium typical configuration is dense layered structure, and the strict screening pass rate is \(P_N\approx0\). Scaling the coefficients as \(c\propto1/N\) (taking c/2 at N=128) is still not enough; the dense branch still wins by \(\Delta F\approx+40\)–\(55\).

Data/scripts: `<historical internal path>/hidden_files/screening-pilot-2026-12-24/pt-stage2/` (`pt_sampler.c`, `analyze_pt.py`, `analyze_mu.py`, `run_formal.sh`, `run_mu.sh`, `run_mu2.sh`, `data/` about 6 MB). Nothing from the cloned repository `repo/` was used; the main paper/game were not changed, and nothing was submitted/pushed and no one was contacted.

---

## 1. One-sentence conclusion

The near-4D equilibrium region and the near-3D basin found in round 1 at N=64 are **both finite-size effects**: at constant coefficients, as N goes from 64 to 128, the free-energy difference of the sparse branch relative to the dense branch, \(\Delta F=F_{\rm sparse}-F_{\rm dense}\), flips from about \(-39\) (sparse wins) to about \(+420\) (dense wins), and the sparse-branch equilibrium weight collapses from \(\approx1\) to \(\sim e^{-420}\). \(P_N\) (the strict screening pass rate) correspondingly collapses from 0.025 (near-4D) / 0.975 (near-3D against the d3 calibration) at N=64 to \(\approx0\) at N=128. The verdict is updated to: **H1/H3 hold only as finite-size phenomena; for both constant c and \(c\propto1/N\) scaling, H0 (no stable manifold phase) is significantly strengthened; H2 still does not hold.**

## 2. Methods

### 2.1 PT implementation and validation

- Replica weights \(\exp(\lambda_r S_{\rm unit}(x)+\mu_r n_{\rm related}(x))\), where \(S_{\rm unit}=\sum_k c_kN_k\) is the action at the target coefficients. Within replicas, the addable/remove-cover MH kernel validated in round 1 is used (Hastings factor as before); adjacent-replica swap acceptance is \(\min(1,\exp[(\lambda_i-\lambda_j)(S_j-S_i)+(\mu_i-\mu_j)(R_j-R_i)])\), satisfying detailed balance for the product measure. Walker labels move with the configurations; a round trip = a label reaching both ends of the ladder in succession.
- Exact small-N validation (N=7, 96,428 states, target-replica moments vs exact enumeration):
  - λ ladder (0→1, 8 replicas, near-4D c): sampled f 0.2286±0.0078 vs exact 0.2276 (z=0.13); action z=-0.01; swap acceptance 0.82–0.88, 99 round trips.
  - μ ladder (λ=1, μ=-0.7→0, chain initialization): f z=-0.41, action z=0.09, height z=-0.75; 215 round trips.
  - MBAR/TI free-energy difference (N=7, λ 0→1): MBAR 6.098, TI 6.101, BAR 6.101, exact value 6.073.
- Branch division declared in advance: sparse branch f<0.25, dense branch f≥0.25; threshold sensitivity at 0.20/0.30/0.35 is also reported (see §3.3).

### 2.2 Two ladders: λ-PT and μ-umbrella PT

PT was first run along the coefficient scaling λ·c (N=64: 16 replicas λ=0→1; N=128: 24 replicas; dual empty/chain initialization; 400,000–1,000,000 steps per replica). The result was that **λ-PT cannot cross branches**: swap acceptance is healthy (N=64 near-4D empty 0.40–0.48, 68 round trips; N=128 empty 0.27–0.41, 6 round trips), but the empty initialization stays in the sparse branch throughout and the chain initialization stays in the dense branch — label round trips are not branch transitions, and branch mixing under the uniform measure at the low-λ end is itself slow. The λ-PT TI/MBAR free energies are therefore **branch-restricted**: for example, near-4D at N=128, the empty-branch TI \(\Delta F(\lambda:0\to1)=1451.5\) and the chain branch (partial data; the run was interrupted by a service restart) 1298.0, whose difference of about 154 is only part of the inter-branch difference (the branch weight difference at λ=0 is not included).

An order-parameter umbrella-PT was therefore used instead: target c fixed, ladder \(\mu\cdot n_{\rm related}\) (negative μ penalizes the number of relations and forces sparsity). The μ scan (dual initialization + mixed initialization) gives:

- the branch-restricted observables of the two branches, \(\langle R\rangle_{\rm sparse}(\mu)\) and \(\langle R\rangle_{\rm dense}(\mu)\) (empty/chain initializations staying in their respective branches, with the full hysteresis loop visible);
- under mixed initialization, the branch-interface position \(\mu^*\) (the boundary between sparse/dense replicas; interface swap acceptance at N=128 is only 0.002–0.004, with 0 round trips — a first-order-like jump that PT itself cannot cross, reported as such);
- the branch free-energy difference from thermodynamic integration, \(\Delta F(0)=\int_{\mu^*}^{0}(\langle R\rangle_{\rm dense}-\langle R\rangle_{\rm sparse})\,d\mu\). The error comes mainly from locating \(\mu^*\): \(d\Delta F\approx(\langle R\rangle_{\rm de}-\langle R\rangle_{\rm sp})\,d\mu^*\), with the \(\langle R\rangle\) difference about 4900 at N=128, so \(\mu^*\) ±0.005 corresponds to \(\Delta F\) ±25. Relative to \(\Delta F\) itself (hundreds), this suffices to determine the sign and order of magnitude.

## 3. Results

### 3.1 Near-4D direction c=(-1.05,-0.35,-0.35,-0.35)

| N | \(\mu^*\) | \(\Delta F=F_{\rm sp}-F_{\rm de}\) (μ=0) | Sparse-branch weight | Equilibrium typical configuration at the target replica | \(P_N\) (d4 strict) |
|---|---|---|---|---|---|
| 64 | ≈+0.07 | ≈-39 (-31…-47 for μ*∈[0.06,0.08]) | \(\approx1\) | f=0.134, d_MM=3.65, height 3.6, link frac 0.85 | 0.025 |
| 128 | ≈-0.0825 | ≈+420 (+408…+457 for μ*∈[-0.09,-0.08]) | \(\sim e^{-420}\) | dense branch f=0.77, d_MM=1.40, height 27.9, link frac 0.06 | \(\approx0\) |

- N=64 mixed μ-PT: the sparse branch equilibrates up to μ=0.03, flipping appears at μ=0.05–0.07, the dense branch wins at μ=0.08, interface \(\mu^*\approx0.07\); swap rates 0.67–0.92 (0.19 at the interface), 208 round trips. The λ-PT empty target replica has f=0.134, \(P_N=0.025\), consistent with round 1; the chain-initialization λ-PT target has sparse occupancy 0.44 and TI differing from empty by 10.5 — that run is not equilibrated (dense configurations are continually injected by swaps), so no equilibrium conclusion is drawn from it; it serves only as a hysteresis record.
- N=128 mixed μ-PT (μ=-0.13…-0.04, step 0.005): all sparse for μ≤-0.085 (f≈0.116), all dense for μ≥-0.080 (f≈0.64), interface swap acceptance 0.004, 0 round trips. The sparse-branch conditional observables (empty initialization) are f=0.122, d_MM=3.76, but its equilibrium weight is \(\sim e^{-420}\), so it does not constitute a typical phase.

### 3.2 Near-3D direction c=(-1.0,-0.2,0.2,-0.2)

| N | \(\mu^*\) | \(\Delta F\) (μ=0) | Sparse-branch weight | Equilibrium typical configuration at the target replica | \(P_N\) |
|---|---|---|---|---|---|
| 64 | no branch separation (single-phase crossover) | threshold-dependent, order \(\lesssim\) a few | — | f=0.234, d_MM=2.98, d_int=3.05, height 5.4, link frac 0.47 | d3: 0.975; d4: 0 |
| 128 | ≈-0.125 | ≈+450 (+391…+483 for μ*∈[-0.14,-0.11]) | \(\sim e^{-450}\) | dense branch f=0.64, d_MM=1.66, height 15.7, link frac 0.09 | \(\approx0\) |

- At N=64 the dual-initialization λ-PT runs agree completely (TI 356.7 vs 356.9, identical target f/d_MM, 9/10 round trips): the near-3D basin at N=64 is a genuine equilibrium single phase, with no hysteresis in the μ scan. The so-called "branch weight" here is only a threshold cut of a unimodal distribution by f (p_sparse≈0.80 at thr=0.25) and carries no phase-separation meaning.
- At N=128 it collapses likewise: sparse-branch conditional observables f=0.156, d_MM=3.47 (no longer 3D-like; the dimension drifts upward with N), weight \(\sim e^{-450}\). **The near-3D basin is not a stable phase either.**

### 3.3 Threshold sensitivity and scaling c∝1/N

- At thresholds 0.20/0.25/0.30/0.35, the N=64 near-4D \(\Delta F\) is -36…-37 (under the same μ* estimate); at N=128 the f gap between branches is huge in both directions (0.12 vs 0.64–0.77), so the threshold choice does not affect the conclusion.
- Coefficient scaling \(c\propto1/N\) (c/2 at N=128, mixed μ-PT): the interface in both directions is at \(\mu^*\approx-0.025\), with \(\Delta F(0)\approx+55\) (near-4D) / +40 (near-3D), and the target replica is still the dense branch (f=0.46/0.38, d_MM=2.11/2.37), \(P_N\approx0\). **1/N scaling is not enough to preserve the sparse branch**; the critical scaling \(\lambda_c(N)\) decreases with N faster than 64/N (\(\lambda_c>1\) at N=64, \(\lambda_c<0.5\) at N=128).

### 3.4 Equilibration diagnostics summary (honest version)

- Swap acceptance: λ-PT 0.27–0.48 (N=64/128 empty), μ-PT within a branch 0.63–0.92, **0.002–0.004 at the branch interface**.
- Round trips: 208 for N=64 μ-PT mixed (genuine round trips); 0 for N=128 mixed μ-PT — the interface cannot be crossed, and \(\Delta F\) comes from branch TI integration + interface location, not from counting inter-branch tunnelling.
- Dual-initialization consistency: complete agreement for near-3D at N=64; in the remaining combinations the two initializations stay in different branches (hysteresis), and the equilibrium verdict comes from the position of \(\mu^*\) relative to 0 and the sign of \(\Delta F\), not from occupancy averaging.
- A service restart interrupted the λ-PT N=128 chain run (partial data retained, TI for reference only); the μ-PT conclusions are unaffected.

## 4. Verdict update

- **H2 (candidate 4D manifold phase): does not hold** (as in round 1, and more strongly).
- **H1 (finite-size near-4D candidate): holds but now characterized** — it is an N=64 finite-size equilibrium region whose weight collapses exponentially with N (\(\Delta F\) per element going from -0.6 to +3.3), not a precursor of a continuum phase.
- **H3 (non-4D stable phase): downgraded** — the near-3D basin likewise equilibrates only at N=64, with weight \(\sim e^{-450}\) at N=128.
- **H0 (no stable manifold phase): significantly strengthened** — for both constant c and \(c\propto1/N\) scaling, and in both directions, the sparse manifoldlike branch's equilibrium weight at N=128 is negligible. What is not excluded: stronger coefficient scaling \(c(N)\) (such as the \(\lambda_c(N)\) scaling itself), other action directions, and the unlabelled measure — these are new questions, not conclusions of this pilot.
- The target-aware/target-blind distinction is unchanged: the near-4D region was located in a target-aware way; its collapse conclusion is independent of how it was located. Conclusions under the Euclideanized, naturally labelled measure do not extrapolate to Lorentzian dynamics.

## 5. Next steps (ordered by cost-effectiveness)

1. **Measure the \(\lambda_c(N)\) scaling**: locate the branch interface \(\mu^*(\lambda)\) or the critical coupling at N=32/48/64/96/128, and judge whether a \(c(N)\) scaling law exists that keeps the sparse branch alive; if \(\lambda_c\to0\) faster than any power law, the screening route within this action family is closed.
2. If an exact value of \(\Delta F\) is wanted (rather than ±25 order of magnitude), use Wang–Landau with R as the order parameter to measure the density-of-states ratio; for the current verdict (sign and hundreds order of magnitude) this is not necessary.
3. Screen a different action family (e.g. containing N5+, or a BDG-style cancelling structure so that the action strength does not grow as N²) — the collapse mechanism in this family is that the sparse branch's total \(N_k\) \(\sim N^2\) is penalized by the all-negative coefficients while the dense branch's \(N_k\sim N\) escapes the penalty, and a cancelling action might avoid this mechanism.
4. N=256 is only worth running after a surviving scaling is found.

**Overall assessment:** PT turned round 1's "undecided" into a verdict — the sparse manifoldlike branch is a genuine equilibrium at N=64 and its weight collapses to the \(e^{-420}\) level at N=128. aily's screening idea successfully located the manifoldlike region and measured its finite-size nature; within this action family, neither 4D (nor 3D) is a thermodynamic phase. The next question changes from "is there a basin?" to "is there a scaling law that can preserve it?".
