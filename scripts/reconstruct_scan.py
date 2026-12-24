#!/usr/bin/env python3
"""Rebuild structured scan results from per-point files for completed points.
The coarse scan was stopped after all landmark points and 63/83 total points
because of CPU throttling; remaining points were redundant random directions.
"""

if __name__ == "__main__" and any(a in ("-h", "--help") for a in __import__("sys").argv[1:]):
    print(__doc__)
    raise SystemExit(0)
import csv, json, os
import numpy as np
import pilot

calib = json.load(open(os.path.join(pilot.DATA, "calibration_N64.json")))
calib4 = calib["sprinkle_d4"]
done = []
for line in open(os.path.join(pilot.DATA, "scan64.log")):
    parts = line.split()
    if parts and "=" in line:
        done.append(parts[0])
pts = dict(pilot.scan_points())
results = []
for name in done:
    if name not in pts:
        continue
    c = pts[name]
    out = {"name": name, "c": list(c), "N": 64, "inits": {}}
    for init in ["empty", "chain"]:
        tag = f"scan_N64_{name}_{init}"
        series = list(csv.DictReader(open(os.path.join(pilot.DATA, tag + ".csv"))))
        snaps = pilot.parse_snapshots(os.path.join(pilot.DATA, tag + ".snap"), 64)
        obs = [pilot.observables(A) for A in snaps]
        scores = [pilot.score_obs(o, calib4) for o in obs]
        fser = np.array([float(r["ordering_fraction"]) for r in series])
        out["inits"][init] = dict(
            summary=pilot.summarize_obs(obs),
            score_mean=float(np.nanmean(scores)),
            pass_frac=float(np.mean([s < 1.5 and 3.3 <= o["d_mm"] <= 4.7 and 3.1 <= o["d_int"] <= 4.9
                                     for s, o in zip(scores, obs)])),
            f_series_mean=float(fser.mean()), f_series_sd=float(fser.std()),
            acceptance=float(series[-1]["accepted_cum"]) / 250000,
            n_snap=len(obs))
    e, ch = out["inits"]["empty"], out["inits"]["chain"]
    out["init_df"] = abs(e["f_series_mean"] - ch["f_series_mean"])
    out["init_dscore"] = abs(e["score_mean"] - ch["score_mean"])
    out["score_mean"] = 0.5 * (e["score_mean"] + ch["score_mean"])
    out["pass_frac"] = 0.5 * (e["pass_frac"] + ch["pass_frac"])
    out["equilibrated"] = bool(out["init_df"] < 0.03 and out["init_dscore"] < 0.75)
    results.append(out)
results.sort(key=lambda r: r["score_mean"])
json.dump(results, open(os.path.join(pilot.DATA, "scan_N64_partial.json"), "w"), indent=1)
print(f"reconstructed {len(results)} points")
for r in results[:10]:
    e, ch = r["inits"]["empty"]["summary"], r["inits"]["chain"]["summary"]
    print(f"{r['name']:18s} score={r['score_mean']:.2f} pass={r['pass_frac']:.2f} "
          f"eq={r['equilibrated']} df={r['init_df']:.3f} f=({e['f']:.3f}/{ch['f']:.3f}) "
          f"dMM=({e['d_mm']:.2f}/{ch['d_mm']:.2f}) h=({e['height']:.1f}/{ch['height']:.1f}) "
          f"lf=({e['link_frac']:.2f}/{ch['link_frac']:.2f})")
print("equilibrated points:", sum(r["equilibrated"] for r in results))
print("max pass_frac:", max(r["pass_frac"] for r in results))
