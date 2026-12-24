# The Full BDG Phase Diagram: Phase Structure of the Unrestricted Ensemble along BDG2/BDG4 as a Function of β (2026-12-24)

> ⚠️ **EN:** The μ-umbrella \(\Delta F\) values in this report are **superseded**: the occupancy method was falsified by later runs (sign instability at fixed parameters; the interface is pinned by initialization parity). They are retained only as an audit trail and **must not be cited quantitatively** — qualitative indication only. The qualitative conclusions rest on hysteresis, metastable-branch structure, zero strict pass rates, the KR conditional-ensemble structure, and the \(N^2\)-penalty / entropy–dense-pincer mechanisms. See the correction note in the synthesis report and §6 of the manuscript.

## English Abstract

We map the phase structure of the unrestricted (naturally labelled, Euclideanized) causal-set ensemble along the BDG2 $(-2,4,-2,0)$ and BDG4 $(-1,9,-16,8)$ action directions, weight $\exp(\beta S)$, for $N=64,96,128$ and $\beta$ up to 1.5, with empty/chain dual initialization and the minimal panel ($d_{\rm int}$ + height + link fraction, $d_{\rm mid}$ held out, $d_s^{\rm peak}$ as a feature, $f/d_{\rm MM}$ recorded only). Two metastable branches coexist over almost the whole $\beta$ range: an entropy/KR branch ($f\approx0.22$–0.36, height 2–4, $d_{\rm int}$ undefined) that deforms into a layered-sparse branch at strong coupling, and a dense/layered branch that collapses toward a near-total order ($f\to0.99$, height $\sim N/2$, $d_{\rm int}\approx1.0$) and freezes (acceptance $\approx0$). The chain branch collapses at a spinodal-like $\beta_{\rm sp}\approx0.04$–0.05 (BDG4) and $\approx0.14$–0.18 (BDG2), weakly decreasing with $N$. Hysteresis, a persistent branch gap in $f$, and interface swap acceptance of 0.004–0.02 indicate a first-order transition, but the equilibrium $\beta_c(N)$ could **not** be pinned: $\mu$-umbrella occupancy boundaries are pinned by initialization parity and do not migrate on accessible timescales (verified at $\beta=0$, where both branches are stable for $\mu=0.15$–0.35 at $N=128$), so $\Delta F$ estimates from this method—including, by implication, the stage-3 value $\Delta F\approx+290$—must be treated as unreliable. The strong-coupling dense branch is sampling-inaccessible; no manifoldlike phase appears anywhere. Unlike dimensionally restricted ensembles (Cunningham & Surya), where the entropy-dominated phase is manifold-like, here the entropy phase is KR/non-manifoldlike because restriction removes the KR configurations that dominate the unrestricted counting.

## 1. Methods

- Ensemble: naturally labelled posets, weight \(\exp(\beta S)\), \(S=\sum c_kN_k\); BDG2 \(c/\beta=(-2,4,-2,0)\), BDG4 \(c/\beta=(-1,9,-16,8)\). Euclideanized conclusions do not extrapolate to Lorentzian quantum dynamics.
- Scan: BDG4 \(\beta\in\{0,0.01,\dots,0.06,0.08,0.10,0.15,0.20,0.30,0.50,0.80,1.20,1.50\}\) (16 points), BDG2 \(\beta\in\{0,0.02,0.04,0.07,0.10,0.14,0.18,0.24,0.30,0.40,0.60,0.90,1.20,1.50\}\) (14 points); \(N=64/96/128\), empty/chain dual initialization, 90 points in total. Numbers of proposals 500,000/400,000/320,000 for \(N=64/96/128\) respectively (burn-in 1/4), with the corrected addable/cover kernel (detailed balance verified; see the Lean companion manuscript).
- Phase determination: minimal panel \(d_{\rm int}\) + height + link fraction, \(d_{\rm mid}\) held out, \(d_s^{\rm peak}\) as a feature, \(f/d_{\rm MM}\) recorded only (\(d_{\rm MM}\) must not be used alone; see the estimator benchmark report).
- \(\Delta F\) attempts: \(\mu\)-umbrella PT (weight augmented by \(\mu n_{\rm related}\)) + branch TI, branch threshold \(f=0.45\) (sensitivity 0.40/0.50, and 0.25 for comparison with stage 3). Short runs (700 sweeps, 27 replicas), long runs (3000 sweeps, 15 replicas, \(\mu\in[-0.20,0.15]\)), and a \(\beta=0\) anchor test were all done; results in §4 — the method fails, reported as such.
- Data/scripts: `<historical internal path>/hidden_files/bdg-phase-diagram-2026-12-24/` (scan.py / mu.py / mu_long.py / analyze_scan.py / figures.py, data/scan, data/mu, data/mu_long).

## 2. Phase structure: two metastable branches coexist throughout

![f vs beta](causal-set-bdg-phase-diagram-f-beta.png)

**Entropy/KR branch (empty initialization)**: at \(\beta=0\), \(f\approx0.22\)–0.26, height 2.1–3.1, link fraction \(\approx1.0\), \(d_{\rm int}\) undefined, \(d_{\rm MM}\approx3.0\) (fake 3D, correctly rejected by the panel). As \(\beta\) increases it deforms into a **layered-sparse branch**: height pinned at \(\approx4\), \(f\approx0.22\)–0.38, link fraction dropping to 0.5–0.6, \(d_{\rm int}\) undefined throughout, \(d_s^{\rm peak}\approx4.4\)–5.1. At strong coupling this branch's \(\langle S\rangle/N^2\) reaches +0.35 (BDG4 \(\beta=1.5,N=128\)), higher than the chain branch's +0.15 — i.e. the action-optimal structure found by the empty branch beats the frozen near-total order.

**Dense/layered branch (chain initialization)**: at low \(\beta\) it is an intermediate layered structure (\(f\approx0.35\)–0.56, height 4–10, \(d_{\rm int}\approx2.8\)–3.6, \(d_{\rm mid}\approx2.6\)–5.0, link fraction 0.27–0.42; the panel quantities look 3D-like, but \(f\)/height match no sprinkling, so it is not manifoldlike). Past the collapse point it rushes toward a near-total order: \(f\to0.97\)–0.99, height \(\sim N/2\) (65–70 at \(N=128\)), \(d_{\rm int}\approx1.04\), link fraction \(\approx0.02\)–0.04, \(d_s^{\rm peak}\approx1.7\)–1.9, and freezes (acceptance \(\approx0.00\)).

**No manifoldlike phase appears at any \(\beta\), any \(N\), or any initialization** (the strict panel pass rate is zero throughout, consistent with stage 3).

### Table 1: Representative points at N=128 (f: empty/chain; h: height; acc: acceptance rate)

| Direction | β | f | h | acc | Branch assignment |
|---|---|---|---|---|---|
| BDG4 | 0 | 0.221/0.514 | 2.2/5.0 | 0.98/0.97 | KR / intermediate |
| BDG4 | 0.02 | 0.224/0.508 | 3.5/7.0 | 0.97/0.89 | KR / intermediate |
| BDG4 | 0.04 | 0.225/0.543 | 3.2/9.9 | 0.95/0.63 | KR / intermediate (pre-collapse) |
| BDG4 | 0.05 | 0.236/0.803 | 4.0/17.8 | 0.91/0.33 | KR / dense |
| BDG4 | 0.10 | 0.259/0.972 | 3.0/54.0 | 0.89/0.04 | layered-sparse / near-total order, frozen |
| BDG4 | 0.50 | 0.268/0.988 | 4.0/66.5 | 0.58/0.00 | layered-sparse / inaccessible |
| BDG4 | 1.50 | 0.224/0.989 | 4.0/69.0 | 0.39/0.00 | layered-sparse / inaccessible |
| BDG2 | 0 | 0.216/0.562 | 2.4/6.1 | 0.98/0.98 | KR / intermediate |
| BDG2 | 0.04 | 0.220/0.471 | 4.0/7.2 | 0.96/0.95 | KR / intermediate |
| BDG2 | 0.10 | 0.223/0.401 | 3.9/6.2 | 0.90/0.80 | KR / intermediate |
| BDG2 | 0.14 | 0.232/0.417 | 3.8/7.0 | 0.88/0.65 | KR / intermediate (pre-collapse) |
| BDG2 | 0.18 | 0.235/0.766 | 4.0/16.0 | 0.81/0.50 | KR / dense |
| BDG2 | 0.24 | 0.256/0.857 | 4.0/23.2 | 0.72/0.24 | layered-sparse / dense |
| BDG2 | 0.60 | 0.221/0.978 | 4.0/57.5 | 0.54/0.00 | layered-sparse / inaccessible |
| BDG2 | 1.50 | 0.240/0.987 | 4.0/67.0 | 0.06/0.00 | layered-sparse (near-frozen) / inaccessible |

Data for all 90 points are in `data/scan_summary.json`. The two initializations agree (\(|\Delta f|<0.03\)) at only 1/90 points (BDG2 \(\beta=0.07,N=64\)); all the rest is hysteresis region — this itself is the main feature of the phase diagram.

## 3. Collapse point β_sp(N) and its drift

The \(\beta\) intervals of the chain-branch \(f\) jump (intermediate → dense):

| Direction | N=64 | N=96 | N=128 |
|---|---|---|---|
| BDG4 | 0.04–0.06 (f 0.38→0.69) | 0.04–0.05 (0.46→0.75) | 0.04–0.05 (0.54→0.80) |
| BDG2 | 0.14–0.24 (0.35→0.71) | 0.14–0.18 (0.44→0.66) | 0.14–0.18 (0.42→0.77) |

That is, \(\beta_{\rm sp}({\rm BDG4})\approx0.045\) and \(\beta_{\rm sp}({\rm BDG2})\approx0.16\), weakly decreasing as \(N\) grows (the collapse becomes steeper and slightly earlier), with magnitude \(\Delta\beta_{\rm sp}\lesssim0.01\) (BDG4) / \(\lesssim0.05\) (BDG2). This is a **spinodal-like collapse point, not a precisely measured equilibrium \(\beta_c\)** (see §4). The branch difference \(\Delta\langle S\rangle/N^2\) (chain − empty) surges near the collapse point (BDG4 \(N=128\): +0.24 at \(\beta=0.04\), +0.40 at 0.05) and turns negative at strong coupling (the empty branch's action overtakes the frozen chain branch):

![delta S vs beta](causal-set-bdg-phase-diagram-deltaS-beta.png)

## 4. ΔF and β_c: method failure, labelled as such (important)

The method of locating \(\mu^*\) from \(\mu\)-umbrella occupancy is **unreliable** in this ensemble, as shown by the following evidence:

1. Short runs (700 sweeps) and long runs (3000 sweeps) give mutually contradictory \(\mu^*\): for BDG4 \(\beta=0.04,N=128\), the short run gives \(\mu^*\approx-0.0125\), \(\Delta F\approx+32\); the long run gives \(\mu^*\approx+0.0125\), \(\Delta F\approx-17\); stage 3 (1500 sweeps, threshold 0.25) gave \(\mu^*\approx-0.09\), \(\Delta F\approx+290\). Even the sign is unstable.
2. Interface swap acceptance is only 0.004–0.02 and label round trips are 0; the occupancy boundary is pinned by the parity interface of the mixed initialization and does not migrate to the equilibrium position on accessible timescales.
3. \(\beta=0\) anchor test: on the \(\mu\) ladder (\(-0.1\) to \(0.7\)) the interface stops exactly at the initialization parity interface (between \(\mu=0.30/0.35\)) at every \(N\); in single-replica dual-initialization runs at \(\mu=0.15\)–0.35, \(N=128\), 5000 sweeps, both branches are stable (empty \(f\approx0.25\)–0.27, chain \(f\approx0.66\)–0.73) and neither flips. The barrier is so large that the equilibrium \(\mu^*\) cannot be located with this sampler/timescale.

**Implication**: the equilibrium \(\beta_c(N)\) was **not precisely measured** in this round, and no pseudo-precise value is reported; only the spinodal collapse point \(\beta_{\rm sp}\) (§3) is given as the location of the transition region (the equilibrium \(\beta_c\) should be near it or below, direction uncertain). At the same time, **the stage-3 value \(\Delta F\approx+290\) (BDG4 \(\beta=0.04,N=128\)), obtained by the same method, is likewise unreliable** — the qualitative conclusion (the dense branch is strong at that \(\beta\) and the sparse-branch weight is suppressed) is supported by the scan hysteresis and the \(\Delta\langle S\rangle\) surge, but the number \(+290\) should no longer be cited. Statements in the negative-result synthesis report that depend on that number should be downgraded to qualitative. The remaining conclusions of the four screening rounds (strict pass rates all zero, KR structure of the conditional ensemble, the panel benchmark) do not depend on \(\Delta F\) values and are unaffected.

## 5. Order of the transition: first order

The evidence consistently points to a first-order transition (rather than continuous/crossover): (i) dual-initialization hysteresis covers almost all \(\beta\) (89/90 points disagree), and the inter-branch \(f\) gap does not close with \(\beta\); (ii) the chain-branch collapse is a jump (\(\Delta f\approx0.3\) within one grid step) and steepens with \(N\); (iii) \(\mu\)-interface swap rates are suppressed to 0.004–0.02 with zero round trips, and the barrier does not vanish with \(N\); (iv) at \(\beta=0\) the two branches coexist over a \(\mu\) interval as wide as \(\Delta\mu\ge0.2\). The specific-heat-like fluctuation \(C/N={\rm Var}(\beta S)/N\) within a metastable branch is dominated by rare jumps and numerically unstable (e.g. BDG4 \(\beta=0.8,N=128\) empty branch \(C/N\approx3200\)) and is not used as scaling evidence — labelled as such.

## 6. Accessibility of the strong-coupling corner

- BDG4 \(\beta\ge0.3\), BDG2 \(\beta\ge0.6\) (\(N=128\)): chain-branch acceptance \(\approx0.00\); the **dense branch is sampling-inaccessible** (frozen in a near-total order, which need not be that branch's equilibrium structure; the layered optimum at \(f\approx0.7\) cannot be reached). The equilibrium phase assignment in this region is **unknown** and is not extrapolated.
- The empty branch remains mobile at strong coupling but slows down: acceptance 0.39 for BDG4 \(\beta=1.5,N=128\); only 0.06 for BDG2 \(\beta=1.5\), near-frozen.
- Conclusions for the \(\beta=O(1)\) corner are therefore limited to: the layered-sparse branch exists and has higher action than the frozen near-total order; no manifoldlike structure appears; the equilibrium winner is undecided.

## 7. Comparison with the literature (dimensionally restricted)

Cunningham & Surya, “Dimensionally Restricted Causal Set Quantum Gravity: Examples in Two and Three Dimensions”, arXiv:1908.11647, *Class. Quantum Grav.* 37, 054002 (2020): in the restricted sample space for \(d=2\) (\(S^1\) topology) / \(d=3\) (\(T^2\)) (generated by causal embeddings of a flat-background latticisation), they find a phase transition between an action-dominated phase (layered, highly connected) and an entropy-dominated phase; within the restricted space the entropy-dominated phase is **manifoldlike**, similar in character to the 2-order results (the above are abstract-level conclusions; the body details were not checked item by item, and uncertain points are not elaborated).

Similarities and differences:
- **Same**: both have a first-order-like competition between an entropy phase and an action/layered phase, and layered, highly connected structure is the common face of the action phase; the near-total order after the chain-branch collapse in this result can be seen as an extreme form of the layered phase.
- **Different (key)**: the entropy phase of the unrestricted ensemble is KR and non-manifoldlike (\(d_{\rm int}\) undefined, height 2–4), not manifoldlike. The reason lies not in the dynamics but in the counting: dimensional restriction deletes the KR configurations from the sample space, forcing the entropy phase to be manifoldlike; without restriction, KR wins by overwhelming numbers. This has the same origin as the negative result of the four screening rounds — the obstacle is in configuration counting itself, and changing the action direction (BDG cancelling type) does not circumvent it.
- **Different**: the transition \(\beta_c\) of the restricted ensemble can be located (the sample space is much smaller and the barrier controllable); in the unrestricted ensemble the barrier is so large that \(\beta_c\) is unmeasurable by this method (§4), which is the difficulty of the unrestricted problem itself, not a numerical oversight.

## 8. Conclusions

1. Phase diagram: the entropy/KR → layered-sparse branch and the intermediate → dense/near-total-order branch coexist with hysteresis throughout; there is no manifoldlike phase; at strong coupling the dense branch is inaccessible and equilibrium is undecided.
2. Collapse points \(\beta_{\rm sp}\approx0.045\) (BDG4) / \(\approx0.16\) (BDG2), weakly decreasing with \(N\); the equilibrium \(\beta_c(N)\) was not precisely measured (the method failure has been located), and no pseudo-value is reported.
3. The evidence for a first-order transition is ample (hysteresis, jump, interface suppression, wide \(\mu\) coexistence).
4. Incidental correction: the stage-3 value \(\Delta F\approx+290\) is unreliable and should be downgraded to qualitative; the rest of the four-round negative result is unaffected.
5. The difference from Cunningham & Surya reduces to counting: restriction deletes KR and only then is the entropy phase manifoldlike; without restriction KR wins — pointing once again to "adding structure" (CDT-style layer restriction / restricted sample space) rather than "changing the action".

*Scope statement: naturally labelled, Euclideanized, \(N\le128\), \(\beta\le1.5\); no extrapolation to Lorentzian quantum dynamics, the unlabelled measure, or \(N\to\infty\).*
