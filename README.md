# Causal-Set Screening Dynamics: Data and Code

Data and code for *Screening Dynamics for a Manifold Phase in Causal Sets:
A Negative Result* (Guorui Chen, draft 2026-12-24), companion to
[causal-set-continuum](https://github.com/cgrjfk/causal-set-continuum).

## Contents

- `scripts/` — sampler (corrected addable/cover kernel, C), screening scans,
  parallel-tempering and conditional-ensemble drivers, dimension-estimator
  benchmark, BDG phase-diagram scan/analysis (Python).
- `summary/` — per-run summary tables (CSV/JSON): pilot scan, PT stage 2,
  BDG stage 3, conditional ensemble stage 4, estimator benchmark, BDG phase
  diagram.
- `reports/` — internal round reports (Chinese, with English abstracts)
  underlying the manuscript, including the correction note on the
  mu-umbrella free-energy estimates.

## Notes

- Raw configuration snapshots and logs (~375 MB) are not in git history;
  they can be regenerated from the scripts with the recorded parameters, or
  provided on request.
- The mu-umbrella ΔF values in stage-2/3 reports are superseded: see the
  correction note in `reports/causal-set-screening-negative-result-2026-12-24.md`
  and §6 of the manuscript. Do not cite them quantitatively.
- Ensemble scope: naturally labelled posets, Euclideanized equilibrium
  ensemble, N ≤ 128.

## License

MIT (see LICENSE).
