# Causal-Set Screening Dynamics: Data and Code

Data and code for *Screening Dynamics for a Manifold Phase in Causal Sets:
A Negative Result in the Naturally Labelled Ensemble* (Guorui Chen, 2026),
companion to
[causal-set-continuum](https://github.com/cgrjfk/causal-set-continuum)
(manuscript source in `paper-screening/` there).

**Question.** Can a generalized interval-abundance action
$S = \sum_{k=1}^{4} c_k N_k$ make four-dimensional manifoldlike causal sets
*typical* in the naturally labelled, Euclideanized equilibrium ensemble,
with typicality surviving as $N$ grows? **Answer (negative):** in the
explored action family, no. Fixing the four-dimensional ordering fraction
does not produce four-dimensional manifold structure: the conditional
typical configuration is Kleitman–Rothschild-type bipartite entropy
structure (0/9600 snapshots pass strict screening at $N=64$–$128$).

## Contents

888 files in total (excluding `__pycache__` bytecode, which is not part
of the repository contents).

- `scripts/` — sampler (corrected addable/cover Metropolis–Hastings kernel,
  C), screening scans, parallel-tempering and conditional-ensemble drivers,
  dimension-estimator benchmark, BDG phase-diagram scan/analysis (Python),
  and `detection_power.py` (screener detection power on fresh $d=4$
  sprinklings; see below).
  Note: a few drivers appear both at the top level of `scripts/` and inside
  the dated subdirectories (identical copies kept from the original runs).
- `summary/` — per-run summary tables (CSV/JSON): pilot scan, PT stage 2,
  BDG stage 3, conditional ensemble stage 4, estimator benchmark, BDG phase
  diagram, and `detection_power_results.json`.
- `reports/` — internal round reports underlying the manuscript. Report
  bodies are in Chinese; each report carries an English title and abstract.
  The English manuscript is in
  [causal-set-continuum/paper-screening](https://github.com/cgrjfk/causal-set-continuum/tree/main/paper-screening).

## Reproducing

Requirements: a C compiler and Python 3 with NumPy (plus Matplotlib for
`figures.py` and SciPy for `bdg-stage3/lp_design.py` only).

The drivers execute sampler binaries named `sampler64` / `sampler128`
next to `pilot.py`; build them from the same source with the matching
compile-time caps:

```sh
cd scripts/screening-pilot-2026-12-24
cc -O2 -DMAXN=64  -DWORDS=1 -o sampler64  screen_sampler.c -lm
cc -O2 -DMAXN=128 -DWORDS=2 -o sampler128 screen_sampler.c -lm
# PT sampler used by the mu-umbrella drivers (method superseded, see below)
cc -O2 -o pt-stage2/pt128mu pt-stage2/pt_sampler.c -lm
cd ../..
# minimal smoke test (small N, seconds)
scripts/screening-pilot-2026-12-24/sampler64 --n 16 --c1 -1 --c2 -0.2 \
  --c3 0.2 --c4 -0.2 --seed 1 --proposals 20000 --burnin 5000 \
  --record-every 1000 --init empty --out /tmp/smoke.csv
# drivers (all support --help; --help never starts a scan)
python3 scripts/pilot.py --help
python3 scripts/benchmark.py
python3 scripts/scan.py --help
# screener detection power (fixed seed 20261226, ~10 s, NumPy only;
# writes summary/detection_power_results.json)
python3 scripts/detection_power.py
```

Paths are repository-relative (override with `SCREENING_PILOT_DIR`,
`DIMENSION_ESTIMATORS_DIR`, `CONDITIONAL_SNAP`, `FIGURE_OUT_DIR`).
Cached scan/mu results are validated against the requested
parameters/seeds (sidecar `.meta.json` for mu runs); a mismatch aborts
instead of silently reusing stale results (set
`SCREENING_FORCE_RERUN=1` to overwrite mu caches deliberately).
Note: `analyze_scan.py`'s `classify()` only names the two metastable
branches (from `f` and height); it is not the manuscript's
manifoldlikeness panel — see the docstring there.

The detection-power table in the manuscript (mandatory-panel TPR/FNR and
strict-pass rates at $N=64$/$128$) is reproduced exactly by
`scripts/detection_power.py`: it is self-contained in this repository
(`observables`/`sprinkling` from `scripts/estimators.py`, which uses
`scripts/pilot.py`; the panel score is vendored verbatim from
`scripts/benchmark.py`), uses fixed seed 20261226 with 200 calibration and
400 test sprinklings per size, and writes
`summary/detection_power_results.json`. Rerunning it regenerates that file
byte-for-byte.

Random seeds are fixed constants in the drivers (recorded in the summary
tables where applicable), so reruns with the recorded parameters reproduce
the summary statistics up to Monte Carlo error. Raw configuration snapshots
and logs (~375 MB) are not in git history; they can be regenerated from the
scripts with the recorded parameters, or provided on request. In
particular the benchmark's `conditional_f09` ensemble needs a regenerated
conditional snapshot (`CONDITIONAL_SNAP=...`); without it the benchmark
prints a warning and omits that ensemble.

## Important correction

The $\mu$-umbrella free-energy ($\Delta F$) values in the stage-2/3 reports
and in the summary JSON data (the `mu_analysis.json` / `mu3_analysis.json` /
`mu_long_analysis.json` files under `summary/`, which carry an in-file
`_correction` field) are **superseded**: the occupancy method was falsified
by later runs (sign instability at fixed parameters). See the correction note in
`reports/causal-set-screening-negative-result-2026-12-24.md` and §6 of the
manuscript. **Do not cite those $\Delta F$ values quantitatively**; the
qualitative conclusions rest on hysteresis, branch structure, and the
conditional-ensemble results.

## Scope

Naturally labelled posets, uniform base measure, Euclideanized equilibrium
ensemble, $N \le 128$. Results do not directly extend to the unlabelled
measure or to Lorentzian quantum summation.

## Citation

If you use this data or code, please cite the manuscript:
Guorui Chen, *Screening Dynamics for a Manifold Phase in Causal Sets:
A Negative Result in the Naturally Labelled Ensemble* (2026), and this
repository:
https://github.com/cgrjfk/causal-set-screening-data

## License

MIT (see LICENSE).
