#!/usr/bin/env python3
"""Dimension-estimator benchmark at N=128 (+ spectral calibration scaling).
Calibration/test split: thresholds & panel calibration from calib half of
sprinkle_d4 only; test half + all fake ensembles used only for evaluation.
"""

if __name__ == "__main__" and any(a in ("-h", "--help") for a in __import__("sys").argv[1:]):
    print(__doc__)
    raise SystemExit(0)
import json, math, os, itertools, time
import numpy as np
from estimators import (observables, sprinkling, layered, kr_bipartite,
                        random_dag, parse_snapshots, spectral_features,
                        spectral_dim_curve, midpoint_dim)

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data"); os.makedirs(DATA, exist_ok=True)
def _repo_root():
    """Locate the repository root (dir containing scripts/ and summary/)."""
    d = HERE
    for _ in range(6):
        if os.path.isdir(os.path.join(d, "scripts")) and os.path.isdir(os.path.join(d, "summary")):
            return d
        d = os.path.dirname(d)
    return HERE

REPO = _repo_root()
SCR = os.environ.get(
    "SCREENING_PILOT_DIR",
    os.path.join(REPO, "scripts", "screening-pilot-2026-12-24"))
# Conditional-ensemble snapshots (~375 MB raw) are not in git; point
# CONDITIONAL_SNAP at a regenerated snapshot to include that ensemble.
COND_SNAP = os.environ.get("CONDITIONAL_SNAP", os.path.join(
    SCR, "conditional-stage4", "data", "win_W1_n128_sprinkle.snap"))
rng = np.random.default_rng(20261224)

def features(A):
    o = observables(A)
    o.update(spectral_features(A))
    r, m = midpoint_dim(A)
    o["mid_ratio"] = r; o["mid_m"] = m
    o["d_mid"] = (-math.log2(r) if r and r > 0 else float("nan"))
    return o

def jittered_layered(N, K, rng):
    cuts = np.sort(rng.choice(np.arange(1, N), size=K - 1, replace=False))
    layer = np.zeros(N, dtype=int)
    for k, c in enumerate(cuts, 1): layer[c:] = k
    return np.triu(layer[:, None] < layer[None, :], 1)

def build_ensembles(N=128, reps=48):
    ens = {}
    for d in [2, 3, 4, 5]:
        ens[f"sprinkle_d{d}"] = [sprinkling(N, d, rng) for _ in range(reps)]
    ens["randdag_fak4"] = [random_dag(N, 0.03, rng) for _ in range(reps)]  # f~0.10, dMM~4
    ens["kr_f09"] = [kr_bipartite(N, 0.18, rng) for _ in range(reps)]
    ens["kr_p05"] = [kr_bipartite(N, 0.5, rng) for _ in range(reps)]
    ens["layered_K4"] = [jittered_layered(N, 4, rng) for _ in range(reps)]
    ens["layered_K8"] = [jittered_layered(N, 8, rng) for _ in range(reps)]
    ens["chain"] = [np.triu(np.ones((N, N), bool), 1)]
    # conditional ensemble snapshots (stage 4, W1 window, sprinkle init -> KR)
    snaps = parse_snapshots(COND_SNAP, 128)
    if not snaps:
        print(f"WARNING: conditional snapshot {COND_SNAP} missing/empty; "
              "conditional_f09 ensemble omitted (raw snapshots not in git; "
              "set CONDITIONAL_SNAP to a regenerated file)")
    if snaps:
        idx = np.linspace(0, len(snaps) - 1, min(reps, len(snaps))).astype(int)
        ens["conditional_f09"] = [snaps[i] for i in idx]
    return ens

def build_n64_extra(reps=48):
    ens = {}
    for d in [3, 4]:
        ens[f"sprinkle_d{d}_N64"] = [sprinkling(64, d, rng) for _ in range(reps)]
    for name, fn in [("near4d_N64", "data/scan5_N64_rellink2_x1.75_empty.snap"),
                     ("near3d_N64", "data/long_N64_sparse_mix_empty.snap"),
                     ("fake_linkstrong_N64", "data/long_N64_linkstrong_a1.6_empty.snap")]:
        snaps = parse_snapshots(os.path.join(SCR, fn), 64)
        if snaps:
            idx = np.linspace(0, len(snaps) - 1, min(reps, len(snaps))).astype(int)
            ens[name] = [snaps[i] for i in idx]
    return ens

KEYS = ["f", "d_mm", "d_int", "d_mid", "mid_ratio", "height", "width_frac",
        "link_frac", "nonlocal_", "ds_peak", "ds_tpeak", "ds_t4", "ds_t8",
        "ds_plateau", "mean_deg"]

def summarize(rows):
    out = {}
    for k in KEYS:
        v = np.array([r[k] for r in rows], float); v = v[np.isfinite(v)]
        out[k] = dict(mean=float(v.mean()) if len(v) else None,
                      sd=float(v.std(ddof=1)) if len(v) > 1 else 0.0,
                      median=float(np.median(v)) if len(v) else None,
                      frac_finite=float(len(v) / max(len(rows), 1)))
    return out

def auc(pos, neg):
    """P(pos > neg) with ties 0.5; NaN dropped pairwise per-sample upstream."""
    pos = np.asarray(pos, float); neg = np.asarray(neg, float)
    pos = pos[np.isfinite(pos)]; neg = neg[np.isfinite(neg)]
    if not len(pos) or not len(neg): return float("nan")
    gt = (pos[:, None] > neg[None, :]).mean()
    eq = (pos[:, None] == neg[None, :]).mean()
    return float(gt + 0.5 * eq)

SD_FLOOR = {"d_mm": 0.25, "d_int": 0.35, "d_mid": 0.5, "height": 0.8,
            "link_frac": 0.06, "width_frac": 0.05, "nonlocal_": 0.03,
            "ds_peak": 0.3, "ds_t4": 0.3, "mean_deg": 1.0}
OLD_KEYS = ["d_mm", "d_int", "height", "link_frac", "width_frac", "nonlocal_"]

def panel_score(row, calib, keys):
    zs = []
    for k in keys:
        if not np.isfinite(row[k]) or calib[k]["mean"] is None: continue
        sd = max(calib[k]["sd"], SD_FLOOR.get(k, 0.1))
        zs.append(((row[k] - calib[k]["mean"]) / sd) ** 2)
    if len(zs) < max(1, len(keys) - 2): return float("nan")
    return float(np.sqrt(np.mean(zs)))

def main():
    t0 = time.time()
    ens = build_ensembles()
    feats = {}
    for name, mats in ens.items():
        feats[name] = [features(A) for A in mats]
        print(name, len(mats), f"{time.time()-t0:.0f}s", flush=True)
    ens64 = build_n64_extra()
    feats64 = {n: [features(A) for A in m] for n, m in ens64.items()}
    for n in feats64: print(n, len(feats64[n]), flush=True)

    # calibration half / test half of sprinkle_d4
    d4 = feats["sprinkle_d4"]; calib_rows, test_rows = d4[:24], d4[24:]
    calib = summarize(calib_rows)
    fakes = [n for n in feats if n not in ("sprinkle_d4",)]
    fake_rows = [r for n in fakes for r in feats[n]]
    # hard fakes: those designed to fake 4D
    hard = ["randdag_fak4", "kr_f09", "conditional_f09"]
    hard_rows = [r for n in hard for r in feats[n]]

    result = {"summaries": {n: summarize(r) for n, r in feats.items()},
              "summaries_N64": {n: summarize(r) for n, r in feats64.items()},
              "calib_d4": calib}

    # per-estimator: distance-to-4 score, AUC vs all fakes & hard fakes,
    # false-positive rate at threshold = 90th pct of calib-half distance
    est = {}
    for k in ["d_mm", "d_int", "d_mid", "ds_peak", "ds_plateau", "height",
              "link_frac", "width_frac", "mean_deg"]:
        target = calib[k]["mean"]
        def dist(rows): return [abs(r[k] - target) if np.isfinite(r[k]) else np.nan for r in rows]
        thr = float(np.nanpercentile(dist(calib_rows), 90))
        # AUC for "closeness": pos should have smaller distance
        a_all = auc([-x for x in dist(test_rows)], [-x for x in dist(fake_rows)])
        a_hard = auc([-x for x in dist(test_rows)], [-x for x in dist(hard_rows)])
        fpr = {}
        for n in fakes:
            dd = dist(feats[n])
            fpr[n] = float(np.mean([(np.isfinite(x) and x <= thr) for x in dd]))
        est[k] = dict(target=target, thr90=thr, auc_all=a_all, auc_hard=a_hard,
                      fpr_by_ensemble=fpr,
                      fpr_hard=float(np.mean([fpr[n] for n in hard])),
                      tpr_test=float(np.mean([x <= thr for x in dist(test_rows)
                                              if np.isfinite(x)])))
    result["estimators"] = est

    # panels
    panels = {
        "old_panel": OLD_KEYS,
        "old+ds_peak": OLD_KEYS + ["ds_peak"],
        "old+d_mid": OLD_KEYS + ["d_mid"],
        "old+d_mid+ds_peak": OLD_KEYS + ["d_mid", "ds_peak"],
        "d_mm+d_int": ["d_mm", "d_int"],
        "d_mm+d_int+d_mid": ["d_mm", "d_int", "d_mid"],
        "d_int+height+link": ["d_int", "height", "link_frac"],
        "d_int+d_mid+height": ["d_int", "d_mid", "height"],
        "d_mm+height+link": ["d_mm", "height", "link_frac"],
    }
    pres = {}
    for pname, keys in panels.items():
        def sc(rows): return [panel_score(r, calib, keys) for r in rows]
        thr = float(np.nanpercentile(sc(calib_rows), 90))
        fpr = {n: float(np.nanmean([x <= thr for x in sc(feats[n])])) for n in fakes}
        pres[pname] = dict(keys=keys, thr90=thr,
                           auc_all=auc([-x for x in sc(test_rows)], [-x for x in sc(fake_rows)]),
                           auc_hard=auc([-x for x in sc(test_rows)], [-x for x in sc(hard_rows)]),
                           fpr_by_ensemble=fpr,
                           fpr_hard=float(np.mean([fpr[n] for n in hard])),
                           tpr_test=float(np.nanmean([x <= thr for x in sc(test_rows)])))
    result["panels"] = pres

    # minimal panel search over subsets of candidate keys (AUC_hard, then size)
    cand = ["d_mm", "d_int", "d_mid", "height", "link_frac", "width_frac",
            "ds_peak", "mean_deg"]
    best = []
    for r in range(1, 6):
        for keys in itertools.combinations(cand, r):
            def sc(rows): return [panel_score(x, calib, list(keys)) for x in rows]
            a = auc([-x for x in sc(test_rows)], [-x for x in sc(hard_rows)])
            best.append((a, r, keys))
    best.sort(key=lambda x: (-x[0], x[1]))
    result["best_subsets_hard"] = [dict(auc_hard=a, size=r, keys=list(k))
                                   for a, r, k in best[:15]]

    # height scaling dimension: sprinkle heights at N=64,128,256,512
    hs = {}
    for d in [2, 3, 4, 5]:
        pts = []
        for N in [64, 128, 256, 512]:
            reps = 24 if N <= 256 else 10
            h = [observables(sprinkling(N, d, rng))["height"] for _ in range(reps)]
            pts.append((N, float(np.mean(h)), float(np.std(h))))
        x = np.log([p[0] for p in pts]); y = np.log([p[1] for p in pts])
        slope = float(np.polyfit(x, y, 1)[0])
        hs[f"d{d}"] = dict(points=pts, slope=slope, d_height=1.0 / slope)
    result["height_scaling"] = hs

    # spectral calibration curves (median ds(t)) N=128,256,512
    spec = {}
    for N in [128, 256, 512]:
        for d in [2, 3, 4, 5]:
            reps = 12 if N < 512 else 6
            curves = []
            for _ in range(reps):
                A = sprinkling(N, d, rng)
                t, P, ds = spectral_dim_curve(A, "link", tmax=80)
                curves.append(ds)
            med = np.nanmedian(curves, axis=0)
            spec[f"N{N}_d{d}"] = dict(
                ds_at={str(i): float(med[i]) for i in [2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64]},
                peak=float(np.nanmax(med[2:41])),
                tpeak=int(np.nanargmax(med[2:41]) + 2))
    result["spectral_calib"] = spec

    json.dump(result, open(os.path.join(DATA, "benchmark_results.json"), "w"), indent=1)
    print(json.dumps({k: {kk: v[kk] for kk in ("auc_all", "auc_hard", "fpr_hard", "tpr_test")}
                      for k, v in est.items()}, indent=1))
    print(json.dumps({k: {kk: v[kk] for kk in ("auc_all", "auc_hard", "fpr_hard", "tpr_test")}
                      for k, v in pres.items()}, indent=1))
    print("best subsets", result["best_subsets_hard"][:5])
    print("height scaling", {k: round(v["d_height"], 2) for k, v in hs.items()})
    print(f"total {time.time()-t0:.0f}s")

if __name__ == "__main__":
    main()
