import zlib
#!/usr/bin/env python3
"""Stage 3 scan: BDG-style cancelling (alternating-sign) action families.
Reuses pilot.py observables/score and parent sampler binaries; data in ./data.
Equilibrium criterion (pre-declared, same as stages 1-2): dual-init
|df|<0.03 and |dscore_d4|<0.75. Strict pass: score<1.5, d_mm and d_int
in the d4 (resp. d3) windows used in stage 2 analyze_mu."""
import csv, json, math, os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
PARENT = os.path.dirname(HERE)
sys.path.insert(0, PARENT)
from pilot import observables, parse_snapshots, score_obs, summarize_obs  # noqa
DATA = os.path.join(HERE, "data"); os.makedirs(DATA, exist_ok=True)

def run_chain(N, c, seed, proposals, burnin, init, tag):
    exe = os.path.join(PARENT, "sampler64" if N <= 64 else "sampler128")
    out_csv = os.path.join(DATA, f"{tag}.csv"); snap = os.path.join(DATA, f"{tag}.snap")
    cmd = [exe, "--n", str(N), "--c1", repr(c[0]), "--c2", repr(c[1]),
           "--c3", repr(c[2]), "--c4", repr(c[3]), "--seed", str(seed),
           "--proposals", str(proposals), "--burnin", str(burnin),
           "--record-every", "5000", "--init", init, "--out", out_csv,
           "--snapshots", snap, "--snapshot-every", "10000"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"sampler failed {tag}: {r.stderr}")
    series = list(csv.DictReader(open(out_csv)))
    return series, snap

def pass_frac(obs, calib, lo, hi, dlo, dhi):
    if not obs: return 0.0
    return float(np.mean([bool(np.isfinite(score_obs(o, calib)) and score_obs(o, calib) < 1.5
                                and lo <= o["d_mm"] <= hi and np.isfinite(o["d_int"])
                                and dlo <= o["d_int"] <= dhi) for o in obs]))

def run_point(args):
    name, c, N, proposals, burnin, calib, prefix = args
    out = {"name": name, "c": list(c), "N": N, "inits": {}}
    for init, seed in [("empty", 31000), ("chain", 32000)]:
        tag = f"{prefix}_N{N}_{name}_{init}"
        series, snap = run_chain(N, c, seed + zlib.crc32(name.encode()) % 100000,
                                 proposals, burnin, init, tag)
        obs = [observables(A) for A in parse_snapshots(snap, N)]
        fser = np.array([float(r["ordering_fraction"]) for r in series])
        entry = dict(summary=summarize_obs(obs) if obs else {},
                     f_series_mean=float(fser.mean()), f_series_sd=float(fser.std()),
                     acceptance=float(series[-1]["accepted_cum"]) / proposals,
                     n_snap=len(obs))
        for d in [2, 3, 4]:
            entry[f"score_d{d}"] = float(np.nanmean(
                [score_obs(o, calib[f"sprinkle_d{d}"]) for o in obs])) if obs else float("nan")
        entry["pass_d4"] = pass_frac(obs, calib["sprinkle_d4"], 3.3, 4.7, 3.1, 4.9)
        entry["pass_d3"] = pass_frac(obs, calib["sprinkle_d3"], 2.5, 3.5, 2.5, 3.7)
        out["inits"][init] = entry
    e, ch = out["inits"]["empty"], out["inits"]["chain"]
    out["init_df"] = abs(e["f_series_mean"] - ch["f_series_mean"])
    out["init_dscore"] = abs(e["score_d4"] - ch["score_d4"])
    out["equilibrated"] = bool(out["init_df"] < 0.03 and out["init_dscore"] < 0.75)
    for k in ["score_d2", "score_d3", "score_d4", "pass_d4", "pass_d3"]:
        out[k] = 0.5 * (e[k] + ch[k])
    return out

def stage(points, label, N=64, proposals=600000, burnin=150000, workers=2):
    calib = json.load(open(os.path.join(PARENT, "data", f"calibration_N{N}.json")))
    jobs = [(name, c, N, proposals, burnin, calib, label) for name, c in points]
    results = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(run_point, j): j[0] for j in jobs}
        for fut in as_completed(futs):
            r = fut.result(); results.append(r)
            e, ch = r["inits"]["empty"], r["inits"]["chain"]
            es, cs = e["summary"], ch["summary"]
            print(f"{r['name']:22s} eq={int(r['equilibrated'])} df={r['init_df']:.3f} "
                  f"sc4={r['score_d4']:.2f} sc3={r['score_d3']:.2f} pass4={r['pass_d4']:.2f} "
                  f"f=({es.get('f',float('nan')):.3f}/{cs.get('f',float('nan')):.3f}) "
                  f"dMM=({es.get('d_mm',float('nan')):.2f}/{cs.get('d_mm',float('nan')):.2f}) "
                  f"dint=({es.get('d_int',float('nan')):.2f}/{cs.get('d_int',float('nan')):.2f}) "
                  f"h=({es.get('height',float('nan')):.1f}/{cs.get('height',float('nan')):.1f}) "
                  f"lf=({es.get('link_frac',float('nan')):.2f}/{cs.get('link_frac',float('nan')):.2f}) "
                  f"acc=({e['acceptance']:.2f}/{ch['acceptance']:.2f})", flush=True)
    results.sort(key=lambda r: r["score_d4"])
    json.dump(results, open(os.path.join(DATA, f"{label}_N{N}.json"), "w"), indent=1)
    return results

BDG2 = (-2., 4, -2, 0); BDG4 = (-1., 9, -16, 8)
def scale(c, s): return tuple(s * x for x in c)
def alt(r, a): return (-a, a * r, -a * r * r, a * r ** 3)

def points_A():
    pts = []
    for b in [0.01, 0.02, 0.04, 0.07, 0.10, 0.14, 0.18, 0.24, 0.30, 0.40, 0.60]:
        pts.append((f"BDG2_b{b}", scale(BDG2, b)))
    for b in [0.003, 0.006, 0.01, 0.016, 0.025, 0.04, 0.06, 0.09, 0.14, 0.20]:
        pts.append((f"BDG4_b{b}", scale(BDG4, b)))
    return pts

def points_C():
    pts = []
    for r, avals in [(1, [0.02, 0.05, 0.10, 0.20]), (2, [0.01, 0.03, 0.06, 0.12]),
                     (3, [0.005, 0.015, 0.03, 0.06]), (4, [0.002, 0.006, 0.012, 0.025])]:
        for a in avals:
            pts.append((f"alt_r{r}_a{a}", alt(r, a)))
    return pts

LP1 = (-1., 12.0111, -25., 13.5128)   # LP max sum c, cancellation+suppression
LP2 = (-1., 17.1978, -25., 0.)        # LP max manifold-chain gap at N=128
def points_B():
    pts = []
    for b in [0.01, 0.02, 0.04, 0.07, 0.10, 0.15]:
        pts.append((f"LP1_b{b}", scale(LP1, b)))
    for b in [0.01, 0.02, 0.04, 0.07, 0.10]:
        pts.append((f"LP2_b{b}", scale(LP2, b)))
    pats = [(1.2,0.8,1.2,0.8),(0.8,1.2,0.8,1.2),(1,1.3,0.7,1),
            (1,0.7,1.3,1),(1.3,1,1,0.7),(0.7,1,1,1.3)]
    for i, pat in enumerate(pats):
        for b in [0.025, 0.04]:
            pts.append((f"BDG4pert{i}_b{b}",
                        tuple(b * c * m for c, m in zip(BDG4, pat))))
    for i, pat in enumerate(pats[:4]):
        for b in [0.10, 0.14]:
            pts.append((f"BDG2pert{i}_b{b}",
                        tuple(b * c * m for c, m in zip(BDG2, pat))))
    for t in [0.25, 0.5, 0.75]:
        mix = tuple((1 - t) * a + t * b for a, b in zip(BDG4, LP1))
        for b in [0.04, 0.07]:
            pts.append((f"BDG4LP1_t{t}_b{b}", scale(mix, b)))
    return pts

if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="Stage 3 BDG-style scan.")
    ap.add_argument("which", nargs="?", default="A",
                    help="scan subset selector (default A)")
    which = ap.parse_args().which
    if which == "A":
        stage(points_A(), "scanA")
    elif which == "B":
        stage(points_B(), "scanB")
    elif which == "B2":  # remainder of B, shorter chains (CPU throttling)
        pts = [p for p in points_B() if p[0].startswith(("BDG2pert2", "BDG2pert3", "BDG4LP1"))]
        stage(pts, "scanB2", proposals=300000, burnin=75000)
    elif which == "C":
        stage(points_C(), "scanC")
    else:
        raise SystemExit(f"unknown stage {which}")
