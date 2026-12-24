#!/usr/bin/env python3
"""Screener detection power on true d=4 sprinklings, N=64 vs 128.

Minimal panel (d_int+height+link_frac), threshold = 90th percentile of
calibration-half panel score (same rule as benchmark.py / adversarial
controls), with mandatory finite d_int (undefined = rejection).
Fresh sprinklings, fixed seed 20261226; enlarged calibration (200) and
test (400) sets per size for stable rates. Also reports bare-panel TPR
(d_int skipped when undefined) and a calib-24 threshold-sensitivity check.

This is the script behind the detection-power table in the manuscript
(N=64 mandatory-panel TPR 0.57 / FNR 0.43 / strict-pass 0.48;
N=128 TPR 0.86 / FNR 0.14 / strict-pass 0.90). It is self-contained
within this repository: `observables`/`sprinkling` come from
`estimators.py` beside this file (which in turn uses `pilot.py` beside
it), and `panel_score`/`SD_FLOOR` are vendored verbatim from
`benchmark.py` beside this file so importing this script has no
benchmark side effects. Requires Python 3 with NumPy only.

Usage:
    python3 scripts/detection_power.py [--help] [output.json]

Default output: summary/detection_power_results.json (repository root
relative to this file). A positional argument overrides the output path.
"""
import json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from estimators import observables, sprinkling  # noqa: E402

# Vendored verbatim from benchmark.py in this directory (SD_FLOOR and
# panel_score); keep in sync with that file.
SD_FLOOR = {"d_mm": 0.25, "d_int": 0.35, "d_mid": 0.5, "height": 0.8,
            "link_frac": 0.06, "width_frac": 0.05, "nonlocal_": 0.03,
            "ds_peak": 0.3, "ds_t4": 0.3, "mean_deg": 1.0}


def panel_score(row, calib, keys):
    zs = []
    for k in keys:
        if not np.isfinite(row[k]) or calib[k]["mean"] is None: continue
        sd = max(calib[k]["sd"], SD_FLOOR.get(k, 0.1))
        zs.append(((row[k] - calib[k]["mean"]) / sd) ** 2)
    if len(zs) < max(1, len(keys) - 2): return float("nan")
    return float(np.sqrt(np.mean(zs)))

def summarize(rows):
    out = {}
    for k in KEYS:
        v = np.array([r[k] for r in rows], float); v = v[np.isfinite(v)]
        out[k] = dict(mean=float(v.mean()), sd=float(v.std(ddof=1)))
    return out

KEYS = ["d_int", "height", "link_frac"]
SEED = 20261226

def wilson(k, n, z=1.96):
    if n == 0: return (float("nan"), float("nan"))
    p = k / n; den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, c - h), min(1.0, c + h))

def measure(N, n_calib=200, n_test=400, rng=None):
    calib_rows = [observables(sprinkling(N, 4, rng)) for _ in range(n_calib)]
    test_rows = [observables(sprinkling(N, 4, rng)) for _ in range(n_test)]
    calib = summarize(calib_rows)
    thr = float(np.nanpercentile([panel_score(r, calib, KEYS) for r in calib_rows], 90))
    sc = [panel_score(r, calib, KEYS) for r in test_rows]
    finite = [np.isfinite(r["d_int"]) for r in test_rows]
    bare = [np.isfinite(s) and s <= thr for s in sc]
    mand = [b and f for b, f in zip(bare, finite)]
    # threshold sensitivity: calib subsamples of 24 (paper-size calibration)
    rng2 = np.random.default_rng(SEED + N)
    tprs24 = []
    for _ in range(200):
        idx = rng2.choice(n_calib, 24, replace=False)
        sub = [calib_rows[i] for i in idx]
        c24 = summarize(sub)
        thr24 = float(np.nanpercentile([panel_score(r, c24, KEYS) for r in sub], 90))
        tprs24.append(float(np.mean([
            np.isfinite(panel_score(r, c24, KEYS)) and panel_score(r, c24, KEYS) <= thr24
            and np.isfinite(r["d_int"]) for r in test_rows])))
    # strict-pass criterion of the screening rounds (paper Sec. methods):
    # score_d4 < 1.5 over six observables, d_mm in [3.3,4.7], d_int in [3.1,4.9]
    six = ["d_mm", "d_int", "height", "link_frac", "width_frac", "nonlocal_"]
    floors = dict(zip(six, [0.25, 0.35, 0.8, 0.06, 0.05, 0.03]))
    calib6 = {}
    for k in six:
        v = np.array([r[k] for r in calib_rows], float); v = v[np.isfinite(v)]
        calib6[k] = (float(v.mean()), float(v.std(ddof=1)))
    def score_d4(r):
        zs = [((r[k] - calib6[k][0]) / max(calib6[k][1], floors[k])) ** 2
              for k in six if np.isfinite(r[k])]
        return float(np.sqrt(np.mean(zs))) if len(zs) >= 4 else float("nan")
    strict = [np.isfinite(score_d4(r)) and score_d4(r) < 1.5
              and 3.3 <= r["d_mm"] <= 4.7 and np.isfinite(r["d_int"])
              and 3.1 <= r["d_int"] <= 4.9 for r in test_rows]
    out = dict(N=N, n_calib=n_calib, n_test=n_test, thr90=thr,
               strict_pass=dict(k=int(sum(strict)), frac=float(np.mean(strict)),
                                wilson95=wilson(int(sum(strict)), n_test)),
               calib_means={k: calib[k]["mean"] for k in KEYS},
               finite_dint=dict(k=int(sum(finite)), n=n_test,
                                frac=float(np.mean(finite)),
                                wilson95=wilson(int(sum(finite)), n_test)),
               tpr_bare=dict(k=int(sum(bare)), frac=float(np.mean(bare)),
                             wilson95=wilson(int(sum(bare)), n_test)),
               tpr_mandatory=dict(k=int(sum(mand)), frac=float(np.mean(mand)),
                                  wilson95=wilson(int(sum(mand)), n_test)),
               fnr_mandatory=float(1 - np.mean(mand)),
               tpr_mandatory_calib24=dict(median=float(np.median(tprs24)),
                                          p10=float(np.percentile(tprs24, 10)),
                                          p90=float(np.percentile(tprs24, 90))))
    return out

if __name__ == "__main__":
    if any(a in ("-h", "--help") for a in sys.argv[1:]):
        print(__doc__)
        raise SystemExit(0)
    out_path = (sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        os.path.dirname(HERE), "summary", "detection_power_results.json"))
    rng = np.random.default_rng(SEED)
    res = {f"N{N}": measure(N, rng=rng) for N in (64, 128)}
    res["seed"] = SEED
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    with open(out_path, "w") as fh:
        json.dump(res, fh, indent=1)
    print(f"wrote {out_path}")
    for N in (64, 128):
        r = res[f"N{N}"]
        print(f"N={N} thr90={r['thr90']:.3f} finite_dint={r['finite_dint']['k']}/{r['n_test']} "
              f"={r['finite_dint']['frac']:.3f} {r['finite_dint']['wilson95']}")
        print(f"  TPR bare={r['tpr_bare']['frac']:.3f} mandatory={r['tpr_mandatory']['k']}/{r['n_test']} "
              f"={r['tpr_mandatory']['frac']:.3f} {r['tpr_mandatory']['wilson95']} FNR={r['fnr_mandatory']:.3f}")
        print(f"  strict-pass TPR={r['strict_pass']['k']}/{r['n_test']} ={r['strict_pass']['frac']:.3f} {r['strict_pass']['wilson95']}")
        print(f"  calib24 sensitivity median={r['tpr_mandatory_calib24']['median']:.3f} "
              f"p10={r['tpr_mandatory_calib24']['p10']:.3f} p90={r['tpr_mandatory_calib24']['p90']:.3f}")
