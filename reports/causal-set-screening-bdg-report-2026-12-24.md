# Causal-Set Screening Dynamics, Stage 3: Re-screening the BDG-Style Cancelling Action Family

> ⚠️ **CORRECTION — μ-umbrella ΔF values withdrawn; do not cite quantitatively.**
> **EN:** The μ-umbrella \(\Delta F\) values in this report are **superseded**: the occupancy method was falsified by later runs (sign instability at fixed parameters; the interface is pinned by initialization parity). They are retained only as an audit trail and **must not be cited quantitatively** — qualitative indication only. The qualitative conclusions rest on hysteresis, metastable-branch structure, zero strict pass rates, the KR conditional-ensemble structure, and the \(N^2\)-penalty / entropy–dense-pincer mechanisms. See the correction note in the synthesis report and §6 of the manuscript.

## BDG-Style Cancelling Action Family (Stage 3)

## English Abstract

We screen Benincasa-Dowker-Glaser-style alternating-sign actions, perturbations, an alternating geometric family, and LP-designed moment-cancelling directions at $N=64$--$128$. Strict screening pass rate is zero everywhere; manifoldlike configurations do not form even a metastable branch in this family. Quantitative $\Delta F$ values herein are superseded (see correction note).

**Date:** 2026-12-24
**Idea:** aily; **Execution:** Nyx
**Status:** Stage 3 complete. **Core result: cancelling coefficients do avoid the \(N^2\)-penalty mechanism of Stage 2, but they do not buy a manifold phase — the opponents become the entropy phase and the dense branch.** At N=64, 74 parameter points were scanned, the strict screening pass rate was 0 everywhere, and only 3 points equilibrated under both initializations, none of them manifoldlike; at N=128, μ-umbrella PT at representative points gives a free-energy difference of the sparse branch (\(f<0.25\)) relative to the dense branch of \(\Delta F\approx+290\) (BDG4 β=0.04) / \(+429\) (LP-designed direction β=0.04), and the sparse branch itself is an entropy-type structure (\(f\approx0.24\), \(d_{\rm MM}\approx2.9\)), not four-dimensional manifoldlike. Even with the μ penalty as strong as \(-0.30\), the fraction of configurations with \(f<0.15\) remains 0.

Data/scripts: `<historical internal path>/hidden_files/screening-pilot-2026-12-24/bdg-stage3/` (`theory.py`, `lp_design.py`, `scan3.py`, `run_mu3.sh`, `analyze_mu3.py`, `data/`, about 30 MB). No content from the cloned repository `repo/` was used; the main paper/game were not modified, and nothing was submitted/pushed and no one was contacted.

---

## 1. One-sentence conclusion

The collapse mechanism in Stage 2 was the all-negative coefficients' penalty on the sparse branch's \(N_k\sim N^2\). BDG-style alternating-sign coefficients do cancel on manifold sprinklings (BDG4 acting on a d=4 sprinkling has \(S/N\approx-0.44\), near-constant; see §2), so there is no \(N^2\) penalty; but the equilibrium competition becomes three-way: the entropy phase (KR type, entropy \(\sim O(N^2)\)), the dense / near-total-order branch (action \(O(N)\) and favoured), and the manifoldlike sparse branch (action \(O(N)\) but not favoured, entropy only sub-\(N^2\)). In the cancelling family scanned, manifoldlike configurations are typical at no coupling: weak coupling gives the entropy phase, strong coupling gives the dense branch, and there is no manifold window in between. **H0 is further strengthened (now covering the cancelling family); H1/H3 gain nothing new; H2 still does not hold.**

## 2. Parameter-family design and theoretical predictions

### 2.1 \(S/N^2\) scaling of each branch (measured on sprinkling/control ensembles, `theory.py`)

Unit-coefficient BDG2 \(=(-2,4,-2,0)\) and BDG4 \(=(-1,9,-16,8)\) (the constant term \(+N\) does not affect sampling and is dropped). \(S=\sum c_kN_k\), weight \(e^{\beta S}\).

| Ensemble | BDG2 \(S/N^2\) (N=128→512) | BDG4 \(S/N^2\) (N=128→512) | BDG4 \(S/N\) (N=512) |
|---|---:|---:|---:|
| sprinkling d=2 | −0.0078 → −0.0019 | −0.0010 → +0.0002 | +0.11 |
| sprinkling d=3 | −0.0326 → −0.0148 | +0.0039 → +0.0020 | +1.02 |
| sprinkling d=4 | −0.0414 → −0.0245 | −0.0036 → −0.0006 | −0.30 |
| sprinkling d=5 | −0.0297 → −0.0212 | −0.0073 → −0.0043 | −2.22 |
| KR bipartite p=0.5 | −0.249 → −0.251 | −0.124 → −0.125 | −64 |
| layered K=4 | −0.375 | −0.188 | −96 |
| chain | \(\approx0\) (\(S/N=0\)) | \(\approx0\) (\(S/N\approx0\)) | \(\approx0\) |
| Random DAG p=0.03 | +0.0085 → +0.0063 | −0.0033 → −0.0183 | −9.35 |

How to read this:

- **The cancellation is real, but only at the matched dimension.** BDG4 at d=4 has \(S/N\) of about \(-0.42,-0.46,-0.44,-0.30\) over N=64…512, i.e. \(S=O(N)\) with no \(N^2\) term; BDG2 at d=2 has \(S/N\approx-1\), near-constant (about 0 once the dropped \(+N\) is restored). BDG2 acting at d=4 instead has \(S/N\) growing like \(\sqrt N\) (−3.3→−12.5), with no cancellation.
- **KR/layered are penalized at \(O(N^2)\)** (\(c_1<0\) with \(N_1\sim\alpha N^2\) and \(N_{2,3,4}\approx0\)): \(-0.125\beta N^2\) for BDG4. But the entropy phase's entropy is also \(O(N^2)\) (naturally labelled poset counting is dominated by KR-type structures, entropy density of order \(0.1\)–\(0.17\)), so beating the entropy phase requires β of order \(O(1)\) (roughly \(\beta\gtrsim1\) for BDG4, \(\beta\gtrsim0.7\) for BDG2, rough estimates).
- **The dense branch wins at \(O(N)\).** The chain has \(S/N\approx0\) and the d=4 manifold branch has \(S/N\approx-0.44\) (unit-coefficient BDG4), i.e. at strong coupling the chain beats the manifold branch by an action advantage of about \(0.44\beta N\); the manifold branch's entropy is sub-\(N^2\) and cannot make up an \(O(N)\) gap unless the coefficients are changed so that the manifold branch's \(S/N\) overtakes the chain's.
- **BDG4 even prefers d=3.** A d=3 sprinkling has BDG4 \(S/N\approx+0.5\)–\(1.0\), higher than d=4's \(-0.44\). Even if a manifold branch won, the winner would more likely be three-dimensional-like than four-dimensional-like (echoing the near-three-dimensional basin of Round 1).
- Alternating geometric family \(c=(-a,ar,-ar^2,ar^3)\): at r=3 the d=4 \(S/N^2\) is positive and grows with N (+0.036 at N=512); at r=2 it is small and negative; the geometric family generally does not satisfy moment cancellation, \(S\) is superlinear with direction set by r, and it is predicted not to produce a stable manifold phase, serving only as a control scan.

### 2.2 Three subfamilies

- **(a) BDG-direction scaling**: \(\beta\cdot c_{\rm BDG2}\), β=0.01…0.60 (11 points); \(\beta\cdot c_{\rm BDG4}\), β=0.003…0.20 (10 points). Includes small β and β entering strong coupling.
- **(b) BDG perturbation neighbourhoods**: 6 sign-preserving perturbation patterns multiplying BDG4 coefficients individually by ±20%/±30% × β=0.025/0.04 (12 points); 4 analogous BDG2 patterns × β=0.10/0.14 (8 points).
- **(c) General alternating families**: geometric family r=1,2,3,4 × 4 strengths (16 points); and linear-programming-designed directions (target-aware, see below) LP1/LP2 and their interpolations with BDG4 (17 points).

LP design (`lp_design.py`): fix \(c_1=-1\) (the KR-penalty scale), constrain alternating signs, \(|c_k|\le25\), moment cancellation \(c\cdot v_4=0\) against the \(N_k\) proportion vector of a d=4 sprinkling, and suppression \(c\cdot p_e\le0\) of all non-d4 control ensembles (layered/KR/random DAG/d=2,3,5 sprinklings, N=256). Two objectives give: LP1 \(=(-1,\,12.01,\,-25,\,13.51)\) (maximizing \(\sum c_k\); the manifold–chain \(S/N\) difference flips from BDG4's \(-0.46\) to about \(+0.45\), N=128 estimate); LP2 \(=(-1,\,17.20,\,-25,\,0)\) (maximizing the N=128 manifold–chain difference). This is the most promising direction of this stage: on paper it simultaneously achieves cancellation, suppression of competing branches, and an \(O(N)\) advantage for the manifold branch.

### 2.3 Prediction

Weak coupling gives the entropy phase, strong coupling the dense branch, with at most a narrow window in between; the LP directions are the only candidates that might open a window, but the large coefficients (\(|c_3|=25\beta\)) give configuration families not included in the LP constraints a chance to slip through, and mixing worsens. The scan results agree with the prediction (§3).

## 3. N=64 scan results

The method follows the first two rounds: dual initialization empty/chain, 600k steps/chain (the 10 B2 supplementary points 300k steps, owing to CPU throttling), burn-in 150k, multi-observable panel + panel distances to the d=2/3/4 calibrations + strict pass rate (score<1.5 with \(d_{\rm MM},d_{\rm int}\) in their windows). The equilibration criterion was declared in advance: dual initialization \(|\Delta f|<0.03\) and \(|\Delta{\rm score}_{d4}|<0.75\).

- **74 parameter points, strict pass rate \(P_{64}\) equal to 0 everywhere** (under both d4 and d3 criteria). The best panel distance is score_d4≈2.82 (BDG2pert3 β=0.10, not equilibrated), far from the pass line 1.5; compare the best equilibrated point of Round 1's all-negative family, score=1.32.
- **Only 3 points meet the equilibration criterion**, none manifoldlike: alt_r1_a0.2 (\(f\approx0.31/0.34\), \(d_{\rm MM}\approx2.6\)), BDG2pert0 β=0.14 (\(f\approx0.29/0.28\), \(d_{\rm MM}\approx2.7\), score_d3=2.07, the best d3 distance overall), BDG2pert1 β=0.10 (\(f\approx0.31/0.29\)). They are structures in which the entropy phase is slightly deformed by the action, height≈4.5, link fraction≈0.55–0.65, still systematically off the three-dimensional calibration (\(f=0.234\), height 6.5, link fraction 0.489).
- **Shape of the phase diagram**: in every direction the empty-branch \(f\) rises monotonically as the coupling strengthens (0.25→0.38) and never moves toward the manifoldlike \(f\approx0.1\); at strong coupling the chain branch stays at near-total order, \(f=0.82\)–0.97. BDG4 β≥0.06, LP1/LP2 β≥0.04 and the strong end of alt r≥2 all enter strong hysteresis. **No equilibrated sparse region like Round 1's \(f\approx0.14\), \(d_{\rm MM}\approx3.6\) appears** — cancelling coefficients reward \(N_2\) (positive coefficient) and push the system denser rather than sparser.
- target-aware and target-blind reported separately: the LP directions are target-aware designs (they used the d=4 calibration proportions), so their failure is a failure of the target-aware route; in the target-blind sense, this stage produced no equilibrated manifoldlike basin at all (not even a three-dimensional one), and the cleanest equilibrated structures remain deformations of the entropy phase.

Excluded range (within N=64, naturally labelled measure, Euclideanized ensemble): BDG2 direction β∈[0.01,0.60], BDG4 direction β∈[0.003,0.20], BDG-coefficient ±30% perturbation neighbourhoods (β=0.025–0.14), alternating geometric family r∈[1,4] (a such that \(|c_4|\) is at most about 1.6), LP-designed directions β∈[0.01,0.15] and the BDG4–LP1 interpolation. Not excluded: the region where β enters \(O(1)\) and can be sampled in equilibrium (the acceptance rate has already fallen to 0.27/0.00 at β=0.2; unreachable by single chains, PT is needed to decide, see the representative-point measurements in §4), actions containing \(N_5+\), and the unlabelled measure.

## 4. N=128 μ-umbrella PT and ΔF

With no manifold candidate at N=64, free-energy differences were still measured at N=128 for three representative points, as discipline requires: BDG4 β=0.04 (\(c=(-0.04,0.36,-0.64,0.32)\)), LP1 β=0.04 (\(c=(-0.04,0.480,-1.0,0.541)\)), BDG2pert0 β=0.14 (an N=64 equilibrated point, \(c=(-0.336,0.448,-0.336,0)\)). The method is as in Stage 2: μ ladder \(-0.30\)…\(+0.05\) (step 0.025, 15 replicas; later refined for BDG4/LP1 to \(-0.18\)…0 with step 0.01 to recheck the interface), empty/chain/mixed initializations, branch thermodynamic-integration \(\Delta F(0)=\int_{\mu^*}^0(\langle R\rangle_{\rm dense}-\langle R\rangle_{\rm sparse})\,d\mu\), branch split \(f<0.25\) for the sparse branch (the Stage 2 convention), with threshold sensitivities 0.15/0.20/0.30 also computed.

Diagnostics (reported as they are): swap acceptance within a branch is 0.42–0.81, **at the branch interface 0.004–0.005, and mixed runs make 0 round trips** (empty runs make 8–10 round trips but stay on the sparse branch throughout; label round trips are not branch crossings); the interface position is located from the branch boundary in the mixed initialization, the refined ladder giving \(\mu^*\in[-0.09,-0.08]\) for both points, taken as \(-0.085\), with a location error of \(\pm0.005\) corresponding to a \(\Delta F\) error of about \(\pm14\) (BDG4) / \(\pm26\) (LP1), plus branch \(\langle R\rangle\) estimation noise, for a total of order \(\pm30\).

| Point | \(\mu^*\) | \(\Delta F=F_{\rm sparse}-F_{\rm dense}\) (thr=0.25) | Sparse-branch weight | μ=0 sparse-branch conditional observables (empty) | μ=0 dense branch (mixed) | \(P_{128}\) |
|---|---:|---:|---:|---|---|---:|
| BDG4 β=0.04 | −0.085 | \(\approx+290\pm30\) | \(\sim e^{-290}\) | f=0.240, d_MM=2.94, h=3.9, lf=0.84, score_d4=2.90 | f=0.67–0.73, d_MM≈1.5, h≈11–13 | 0 |
| LP1 β=0.04 | −0.085 | \(\approx+429\pm30\) | \(\sim e^{-429}\) | f=0.248, d_MM=2.90, h=3.6, lf=0.78, score_d4=2.89 | f=0.90, d_MM=1.18, h=27.5 | 0 |
| BDG2pert0 β=0.14 | ≈−0.10 | \(\approx+73\)…\(+165\) (threshold-dependent) | \(\lesssim e^{-73}\) | (mixed at μ=−0.125: f=0.206, h=4.0, lf=0.74) | f=0.46, d_MM=2.10, h=7.8 | 0 |

Threshold sensitivity: at thr=0.20 the BDG4/LP1 \(\Delta F\) values are larger (+435/+807, coarse-ladder \(\mu^*\) location); at thr=0.15 the fraction with \(f<0.15\) is identically 0 at all three points for all μ (including \(-0.30\)) and \(\mu^*\) does not exist — **manifoldlike sparse configurations do not lose on free energy; they simply do not appear as a metastable branch in this action family**, and forcibly penalizing the relation count with μ cannot squeeze them out either (at μ=−0.30 the empty-branch \(f\) falls only to 0.185–0.196, height≈3.5, still an entropy-type structure).

Comparison with Stage 2: the all-negative family has a genuinely equilibrated sparse branch at N=64 whose weight collapses at N=128, \(\Delta F\approx+420\); the cancelling family does not even have an equilibrated sparse branch at N=64, its N=128 \(\Delta F\) is likewise of order hundreds, and its sparse branch is itself non-manifoldlike. The two failure mechanisms differ: the all-negative family loses to the \(N^2\) penalty, while the cancelling family loses to the entropy–dense pincer, with positive \(c_2\) pushing typical configurations denser.

## 5. Updated verdict

- **H2 (candidate four-dimensional manifold phase): does not hold** (for the third time, now covering the cancelling family).
- **H1 (finite-size near-four-dimensional candidate): nothing new.** This stage has no equilibrated near-four-dimensional region at N=64; Round 1's H1 remains a finite-size phenomenon of the all-negative family, already characterized in Stage 2.
- **H3 (non-four-dimensional stable phase): nothing new.** The best equilibrated point has score_d3=2.07, not approaching the cleanliness of Round 1's near-three-dimensional basin (distance 0.61); BDG4 in theory prefers d=3, but the entropy phase blocks the way.
- **H0 (no stable manifold phase): further strengthened.** It now covers: the all-negative coefficient family (constant c and \(c\propto1/N\)), the BDG2/BDG4 directions and their ±30% perturbations, the alternating geometric family, and the LP-designed moment-cancelling + competition-suppressing directions. Still not excluded: equilibration verdicts in the \(\beta=O(1)\) strong-coupling region (sampling-inaccessible rather than excluded), actions containing \(N_5+\) or non-interval-abundance terms (e.g. nonlocal BDG variants), the unlabelled measure, and Lorentzian dynamics. Conclusions under Euclideanization and the naturally labelled measure are not extrapolated.

## 6. Next steps (ranked by cost-effectiveness)

1. **If screening continues, change the action structure rather than the coefficients**: long-interval terms containing \(N_5+\), or explicit penalties on non-interval observables such as height/width; in the explored subspace of pure \(N_1\)…\(N_4\) linear combinations (all-negative, alternating, cancelling-designed), three rounds have produced no manifold typical phase.
2. **A PT verdict in the \(\beta=O(1)\) region**: rough theory estimates put the entropy phase being overcome at BDG4 β≳1, but the chain's \(O(N)\) advantage is predicted to take over; measuring \(\Delta F\) with μ-PT at β=0.5–1.5 would close this corner at a cost of about one N=128 PT point, with a negative result expected.
3. **Measure sensitivity**: under the unlabelled isomorphism-class measure the KR entropy advantage is greatly weakened, another route in the literature's manifold-phase discussion; its implementation cost is higher than the first two items.
4. N=256 is not worth running before a candidate is found (as concluded in the first two rounds).

**Overall assessment:** cancelling actions solve the \(N^2\)-penalty problem identified in Stage 2, but the problem immediately becomes the entropy–dense pincer, and the positive coefficients push typical configurations denser — manifoldlike configurations do not even form a metastable branch in this family. aily's screening idea has now screened the main subspace of \(N_1\)…\(N_4\) linear actions once over: it can localize manifoldlike regions (all-negative family), measure their finite-size nature (PT), and exclude the cancelling family (this stage). Beyond this point the question becomes one of changing the action structure or the measure.
