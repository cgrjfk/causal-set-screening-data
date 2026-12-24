#!/usr/bin/env python3
"""BDG phase-diagram scan: BDG2/BDG4 x beta grid x N=64/96/128, dual init.
Reuses screening-pilot sampler binaries (corrected addable/cover kernel),
pilot.observables, dimension-estimators spectral_features/midpoint_dim.
Per-point JSON in data/scan/ (resume-safe: existing points skipped).
Panel: minimal (d_int, height, link_frac) + d_mid held-out + d_s^peak
feature + f/d_mm recorded only (d_mm never used alone, per benchmark)."""
import csv, json, math, os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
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
EST = os.environ.get(
    "DIMENSION_ESTIMATORS_DIR",
    os.path.join(REPO, "scripts", "dimension-estimators-2026-12-24"))
sys.path.insert(0, SCR); sys.path.insert(0, EST)
from pilot import observables, parse_snapshots  # noqa
from estimators import spectral_features, midpoint_dim  # noqa

DATA = os.path.join(HERE, "data", "scan"); os.makedirs(DATA, exist_ok=True)
DIRS = {"BDG2": (-2.0, 4.0, -2.0, 0.0), "BDG4": (-1.0, 9.0, -16.0, 8.0)}
GRIDS = {
    "BDG4": [0.0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.10, 0.15,
             0.20, 0.30, 0.50, 0.80, 1.20, 1.50],
    "BDG2": [0.0, 0.02, 0.04, 0.07, 0.10, 0.14, 0.18, 0.24, 0.30, 0.40,
              0.60, 0.90, 1.20, 1.50],
}
PROP = {64: (500000, 125000), 96: (400000, 100000), 128: (320000, 80000)}

def panel_stats(snaps):
    if not snaps:
        return {}
    idx = np.linspace(0, len(snaps) - 1, min(16, len(snaps))).astype(int)
    rows = []
    for i in idx:
        A = snaps[i]
        o = observables(A)
        sf = spectral_features(A)
        r, m = midpoint_dim(A)
        o["d_mid"] = float(-math.log2(r)) if r == r and r > 0 else float("nan")
        o["ds_peak"] = sf["ds_peak"]; o["mean_deg"] = sf["mean_deg"]
        rows.append(o)
    out = {}
    for k in ["f", "d_mm", "d_int", "d_mid", "height", "width_frac",
              "link_frac", "ds_peak", "mean_deg"]:
        v = np.array([r[k] for r in rows], dtype=float)
        out[k] = dict(mean=float(np.nanmean(v)) if np.isfinite(v).any() else None,
                      sd=float(np.nanstd(v)) if np.isfinite(v).any() else None,
                      frac_defined=float(np.isfinite(v).mean()))
    out["n_snap_panel"] = len(rows)
    return out

def run_point(args):
    direction, beta, N = args
    tag = f"{direction}_b{beta:g}_N{N}"
    jpath = os.path.join(DATA, tag + ".json")
    if os.path.exists(jpath):
        # Validate cached result against requested parameters/seeds;
        # never silently reuse a stale cache.
        try:
            old = json.load(open(jpath))
            exp_seeds = {init: seed0 + N * 100 + int(beta * 1000)
                         + (0 if direction == "BDG2" else 500000)
                         for init, seed0 in [("empty", 71000), ("chain", 72000)]}
            ok = (old.get("direction") == direction and old.get("beta") == beta
                  and old.get("N") == N
                  and old.get("c") == [beta * x for x in DIRS[direction]]
                  and all(old.get("inits", {}).get(k, {}).get("seed") == v
                          for k, v in exp_seeds.items()))
        except Exception:
            ok = False
        if ok:
            return tag, "cached"
        raise RuntimeError(
            f"cache {jpath} does not match requested parameters/seeds; "
            "delete it to rerun (refusing to reuse stale results)")
    c = [beta * x for x in DIRS[direction]]
    proposals, burnin = PROP[N]
    exe = os.path.join(SCR, "sampler64" if N <= 64 else "sampler128")
    res = dict(direction=direction, beta=beta, N=N, c=c, inits={})
    for init, seed0 in [("empty", 71000), ("chain", 72000)]:
        seed = seed0 + N * 100 + int(beta * 1000) + (0 if direction == "BDG2" else 500000)
        out_csv = os.path.join(DATA, f"{tag}_{init}.csv")
        snap = os.path.join(DATA, f"{tag}_{init}.snap")
        cmd = [exe, "--n", str(N), "--c1", repr(c[0]), "--c2", repr(c[1]),
               "--c3", repr(c[2]), "--c4", repr(c[3]), "--seed", str(seed),
               "--proposals", str(proposals), "--burnin", str(burnin),
               "--record-every", "5000", "--init", init, "--out", out_csv,
               "--snapshots", snap, "--snapshot-every", "20000"]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError(f"{tag} {init}: {r.stderr}")
        series = list(csv.DictReader(open(out_csv)))
        f = np.array([float(x["ordering_fraction"]) for x in series])
        act = np.array([float(x["action"]) for x in series])
        h = np.array([float(x["height"]) for x in series])
        half = len(f) // 2
        snaps = parse_snapshots(snap, N)
        res["inits"][init] = dict(
            f_mean=float(f.mean()), f_sd=float(f.std()),
            f_first_half=float(f[:half].mean()), f_second_half=float(f[half:].mean()),
            action_mean=float(act.mean()),
            Sunit_mean=float(act.mean() / beta) if beta > 0 else None,
            height_mean=float(h.mean()),
            acceptance=float(series[-1]["accepted_cum"]) / proposals,
            panel=panel_stats(snaps), n_snap=len(snaps), seed=seed)
    e, ch = res["inits"]["empty"], res["inits"]["chain"]
    res["init_df"] = abs(e["f_mean"] - ch["f_mean"])
    res["equilibrated"] = bool(res["init_df"] < 0.03)
    with open(jpath, "w") as fh:
        json.dump(res, fh, indent=1)
    return tag, (f"f {e['f_mean']:.3f}/{ch['f_mean']:.3f} "
                 f"h {e['height_mean']:.1f}/{ch['height_mean']:.1f} "
                 f"acc {e['acceptance']:.2f}/{ch['acceptance']:.2f} eq={int(res['equilibrated'])}")

if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(
        description="BDG phase-diagram scan (90 points; resume-safe, "
                    "cached points are parameter/seed-validated).")
    ap.add_argument("--workers", type=int, default=4,
                    help="parallel worker processes (default 4)")
    args = ap.parse_args()
    jobs = [(d, b, N) for d in DIRS for b in GRIDS[d] for N in (64, 96, 128)]
    print(f"{len(jobs)} points", flush=True)
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(run_point, j): j for j in jobs}
        for fut in as_completed(futs):
            tag, msg = fut.result()
            print(tag, msg, flush=True)
    print("SCAN_DONE")
