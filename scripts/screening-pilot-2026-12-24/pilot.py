#!/usr/bin/env python3
"""Screening-dynamics pilot: exact validation, calibration, parameter scan.
Independent implementation written for this pilot (2026-12-24).
"""
import argparse, zlib, csv, itertools, json, math, os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
os.makedirs(DATA, exist_ok=True)
rng_global = np.random.default_rng(20261224)

# ---------- observables ----------
def mm_f(d):
    return math.gamma(d + 1) * math.gamma(d / 2) / (2 * math.gamma(1.5 * d))

def d_mm(f):
    if f <= 0: return float("nan")
    if f >= mm_f(1.0): return 1.0
    lo, hi = 1.0, 12.0
    if f <= mm_f(hi): return hi
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if mm_f(mid) > f: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

def observables(A):
    """A: bool adjacency, A[i,j]=True iff i precedes j (i<j labels)."""
    N = A.shape[0]
    rel = int(A.sum())
    f = 2.0 * rel / (N * (N - 1)) if N > 1 else 0.0
    M = A.astype(np.int32) @ A.astype(np.int32)  # interior counts
    nk = [int(((M == k) & A).sum()) for k in range(4)]
    rank = np.ones(N, dtype=int)
    for j in range(N):
        prev = np.where(A[:, j])[0]
        if len(prev): rank[j] = 1 + rank[prev].max()
    height = int(rank.max())
    width = int(max((rank == r).sum() for r in range(1, height + 1)))
    def agg_f(mmin):
        num = den = 0; cnt = 0
        ii, jj = np.where(A & (M >= mmin))
        for i, j in zip(ii, jj):
            inside = np.where(A[i] & A[:, j])[0]
            m = len(inside)
            if m >= 2:
                num += int(A[np.ix_(inside, inside)].sum())
                den += m * (m - 1) // 2
                cnt += 1
        if cnt < 5 or den == 0: return float("nan"), cnt
        return num / den, cnt
    f_int, n_int = agg_f(max(4, N // 16))
    f_long, n_long = agg_f(max(8, N // 8))
    return dict(
        N=N, rel=rel, f=f, d_mm=d_mm(f),
        d_int=d_mm(f_int) if f_int == f_int else float("nan"),
        height=height, width=width, width_frac=width / N,
        link_frac=(nk[0] / rel if rel else float("nan")),
        n1=nk[0], n2=nk[1], n3=nk[2], n4=nk[3],
        a1=(nk[0] / rel if rel else float("nan")),
        a2=(nk[1] / rel if rel else float("nan")),
        a3=(nk[2] / rel if rel else float("nan")),
        a4=(nk[3] / rel if rel else float("nan")),
        nonlocal_=(f_long - f) if f_long == f_long else float("nan"),
        n_intervals=n_int,
    )

OBS_KEYS = ["f", "d_mm", "d_int", "height", "width_frac", "link_frac", "nonlocal_"]

def parse_snapshots(path, N):
    snaps = []
    if not os.path.exists(path): return snaps
    with open(path) as fh:
        lines = [ln.strip() for ln in fh if ln.strip()]
    i = 0
    while i < len(lines):
        if lines[i].startswith("SNAP"):
            rows = lines[i + 1:i + 1 + N]
            if len(rows) == N and all(len(r) == N for r in rows):
                snaps.append(np.array([[c == "1" for c in r] for r in rows]))
            i += 1 + N
        else:
            i += 1
    return snaps

# ---------- exact validation ----------
_EXACT_CACHE = {}
def exact_rows(N):
    if N in _EXACT_CACHE: return _EXACT_CACHE[N]
    rows = _exact_rows_uncached(N)
    _EXACT_CACHE[N] = rows
    return rows

def _exact_rows_uncached(N):
    pairs = [(i, j) for i in range(N) for j in range(i + 1, N)]
    P = len(pairs)
    pidx = {p: k for k, p in enumerate(pairs)}
    total = 1 << P
    valid_masks = []
    chunk = 1 << 18
    for start in range(0, total, chunk):
        masks = np.arange(start, min(start + chunk, total), dtype=np.int64)
        bits = ((masks[:, None] >> np.arange(P)[None, :]) & 1).astype(bool)
        ok = np.ones(len(masks), dtype=bool)
        for i in range(N):
            for j in range(i + 1, N):
                for k in range(j + 1, N):
                    ok &= ~(bits[:, pidx[(i, j)]] & bits[:, pidx[(j, k)]] & ~bits[:, pidx[(i, k)]])
        valid_masks.extend(masks[ok].tolist())
    rows = []
    for mask in valid_masks:
        A = np.zeros((N, N), dtype=bool)
        for k, (i, j) in enumerate(pairs):
            if (mask >> k) & 1: A[i, j] = True
        rows.append(observables(A))
    return rows

def exact_moments(N, c):
    rows = exact_rows(N)
    Sarr = np.array([c[0] * o["n1"] + c[1] * o["n2"] + c[2] * o["n3"] + c[3] * o["n4"]
                     for o in rows])
    w = np.exp(Sarr - Sarr.max()); w /= w.sum()
    out = {"n_states": len(rows)}
    for key in ["f", "height", "n1", "n2", "n3", "n4"]:
        vals = np.array([o[key] for o in rows], dtype=float)
        out[key] = float((w * vals).sum())
        out[key + "_sd"] = float(math.sqrt((w * (vals - out[key]) ** 2).sum()))
    out["action"] = float((w * Sarr).sum())
    return out

def run_sampler(N, c, seed, proposals, burnin, record_every, init,
                snapshot_every=0, tag="run"):
    exe = os.path.join(HERE, "sampler64" if N <= 64 else "sampler128")
    out_csv = os.path.join(DATA, f"{tag}.csv")
    snap = os.path.join(DATA, f"{tag}.snap")
    cmd = [exe, "--n", str(N), "--c1", repr(c[0]), "--c2", repr(c[1]),
           "--c3", repr(c[2]), "--c4", repr(c[3]), "--seed", str(seed),
           "--proposals", str(proposals), "--burnin", str(burnin),
           "--record-every", str(record_every), "--init", init,
           "--out", out_csv]
    if snapshot_every > 0:
        cmd += ["--snapshots", snap, "--snapshot-every", str(snapshot_every)]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"sampler failed {tag}: {r.stderr}")
    series = list(csv.DictReader(open(out_csv)))
    return series, snap, r.stderr.strip()

def batch_mean_se(vals, nbatch=20):
    vals = np.asarray(vals, dtype=float)
    batches = np.array_split(vals, nbatch)
    means = np.array([b.mean() for b in batches if len(b)])
    return float(vals.mean()), float(means.std(ddof=1) / math.sqrt(len(means)))

def stage_exact():
    cases = [
        (7, (-0.30, 0.50, -0.20, 0.10)),
        (7, (0.15, -0.35, 0.45, -0.25)),
        (6, (-0.80, 1.20, -0.60, 0.30)),
    ]
    results = []
    for idx, (N, c) in enumerate(cases):
        ex = exact_moments(N, c)
        series, _, log = run_sampler(N, c, seed=9100 + idx, proposals=3000000,
                                     burnin=300000, record_every=500,
                                     init="empty", tag=f"exact_case{idx}")
        row = {"case": idx, "N": N, "c": c, "n_states": ex["n_states"], "log": log}
        for key, col in [("f", "ordering_fraction"), ("height", "height"),
                         ("n1", "n1"), ("n2", "n2"), ("n3", "n3"), ("n4", "n4"),
                         ("action", "action")]:
            vals = [float(r[col]) for r in series]
            mean, se = batch_mean_se(vals)
            row[key] = {"exact": ex[key], "mc": mean, "mc_se": se,
                        "z": (mean - ex[key]) / se if se > 0 else float("nan")}
        results.append(row)
        print(f"case{idx} N={N} c={c} states={ex['n_states']} "
              f"f exact={row['f']['exact']:.5f} mc={row['f']['mc']:.5f}±{row['f']['mc_se']:.5f} z={row['f']['z']:.2f} "
              f"action exact={row['action']['exact']:.4f} mc={row['action']['mc']:.4f}±{row['action']['mc_se']:.4f} z={row['action']['z']:.2f}",
              flush=True)
    json.dump(results, open(os.path.join(DATA, "exact_validation.json"), "w"), indent=1)
    return results

# ---------- calibration ensembles ----------
def sprinkling(N, d, rng):
    u = rng.random(N)
    s = 1 - (1 - u) ** (1.0 / d)          # |t|
    t = s * rng.choice([-1, 1], size=N)
    R = 1 - s
    if d == 2:
        x = (rng.random(N) * 2 - 1)[:, None] * R[:, None]
    else:
        g = rng.normal(size=(N, d - 1))
        g /= np.linalg.norm(g, axis=1, keepdims=True)
        x = g * (R * rng.random(N) ** (1.0 / (d - 1)))[:, None]
    order = np.argsort(t)
    t, x = t[order], x[order]
    dt = t[None, :] - t[:, None]
    dx2 = ((x[None, :, :] - x[:, None, :]) ** 2).sum(axis=2)
    A = (dt > 0) & (dt ** 2 > dx2)
    return np.triu(A, 1)

def layered(N, K):
    bounds = [round(i * N / K) for i in range(K + 1)]
    layer = np.zeros(N, dtype=int)
    for k in range(K): layer[bounds[k]:bounds[k + 1]] = k
    return np.triu(layer[:, None] < layer[None, :], 1)

def kr_bipartite(N, p, rng):
    A = np.zeros((N, N), dtype=bool)
    h = N // 2
    A[:h, h:] = rng.random((h, N - h)) < p
    return A

def random_dag(N, p, rng):
    A = np.triu(rng.random((N, N)) < p, 1)
    # transitive closure, labels are topological
    for i in range(N - 2, -1, -1):
        js = np.where(A[i])[0]
        if len(js): A[i] |= A[js].any(axis=0)
    return np.triu(A, 1)

def calib_ensembles(N, reps, seed0=4242):
    rng = np.random.default_rng(seed0 + N)
    ens = {}
    for d in [2, 3, 4, 5]:
        ens[f"sprinkle_d{d}"] = [sprinkling(N, d, rng) for _ in range(reps)]
    for K in [2, 3, 4, 8]:
        ens[f"layered_K{K}"] = [layered(N, K)]
    ens["kr_bip_p0.5"] = [kr_bipartite(N, 0.5, rng) for _ in range(reps)]
    for p in [0.01, 0.02, 0.03]:
        ens[f"randdag_p{p}"] = [random_dag(N, p, rng) for _ in range(reps)]
    return ens

def summarize_obs(obs_list):
    out = {}
    for k in OBS_KEYS + ["a1", "a2", "a3", "a4"]:
        vals = np.array([o[k] for o in obs_list], dtype=float)
        vals = vals[np.isfinite(vals)]
        out[k] = float(vals.mean()) if len(vals) else float("nan")
        out[k + "_sd"] = float(vals.std(ddof=1)) if len(vals) > 1 else 0.0
    return out

def stage_calib(N=64, reps=40):
    ens = calib_ensembles(N, reps)
    rows = {}
    for name, mats in ens.items():
        obs = [observables(A) for A in mats]
        rows[name] = summarize_obs(obs)
        r = rows[name]
        print(f"N={N} {name:16s} f={r['f']:.3f} dMM={r['d_mm']:.2f}±{r['d_mm_sd']:.2f} "
              f"dint={r['d_int']:.2f}±{r['d_int_sd']:.2f} h={r['height']:.1f} "
              f"linkfrac={r['link_frac']:.3f} widthfrac={r['width_frac']:.3f} nonloc={r['nonlocal_']:.3f}",
              flush=True)
    json.dump(rows, open(os.path.join(DATA, f"calibration_N{N}.json"), "w"), indent=1)
    return rows

# ---------- scan ----------
SD_FLOOR = {"d_mm": 0.25, "d_int": 0.35, "height": 0.8,
            "link_frac": 0.06, "width_frac": 0.05, "nonlocal_": 0.03}
SCORE_KEYS = list(SD_FLOOR.keys())

def score_obs(o, calib4):
    zs = []
    for k in SCORE_KEYS:
        if not np.isfinite(o[k]) or not np.isfinite(calib4[k]): continue
        sd = max(calib4[k + "_sd"], SD_FLOOR[k])
        zs.append(((o[k] - calib4[k]) / sd) ** 2)
    if len(zs) < 4: return float("nan")
    return math.sqrt(np.mean(zs))

def scan_points():
    pts = []
    for beta in [0.0, 0.03, 0.06, 0.09, 0.12, 0.15, 0.18, 0.24, 0.30]:
        pts.append((f"BDG2_b{beta}", (-2 * beta, 4 * beta, -2 * beta, 0.0)))
    for beta in [0.01, 0.02, 0.03, 0.045, 0.06, 0.09, 0.12]:
        pts.append((f"BDG4_b{beta}", (-beta, 9 * beta, -16 * beta, 8 * beta)))
    for a in [0.02, 0.05, 0.10, 0.20, 0.40]:
        pts.append((f"link_a{a}", (-a, 0.0, 0.0, 0.0)))
    # interpolations BDG2<->BDG4 direction at matched strength, and
    # BDG2 + extra link penalty / N2 reward variants
    for t in [0.25, 0.5, 0.75]:
        for beta in [0.03, 0.06]:
            c = tuple(beta * ((1 - t) * a + t * b) for a, b in
                      zip((-2, 4, -2, 0), (-1, 9, -16, 8)))
            pts.append((f"mix_t{t}_b{beta}", c))
    rng = np.random.default_rng(777)
    for i in range(28):
        theta = rng.normal(size=4)
        theta[0] = -abs(theta[0]) - 0.3   # bias: penalise links
        theta /= np.linalg.norm(theta)
        for beta in [0.06, 0.14]:
            pts.append((f"rand{i}_b{beta}", tuple(beta * theta)))
    return pts

def run_point(args):
    name, c, N, proposals, burnin, calib4 = args
    out = {"name": name, "c": list(c), "N": N, "inits": {}}
    for init, seed in [("empty", 1000), ("chain", 2000)]:
        tag = f"{os.environ.get('TAG_PREFIX','scan')}_N{N}_{name}_{init}"
        series, snap, log = run_sampler(
            N, c, seed=seed + zlib.crc32(name.encode()) % 100000, proposals=proposals,
            burnin=burnin, record_every=5000, init=init,
            snapshot_every=10000, tag=tag)
        snaps = parse_snapshots(snap, N)
        obs = [observables(A) for A in snaps]
        summ = summarize_obs(obs) if obs else {}
        scores = [score_obs(o, calib4) for o in obs]
        fser = np.array([float(r["ordering_fraction"]) for r in series])
        acc = float(series[-1]["accepted_cum"]) / proposals if series else float("nan")
        lag1 = float(np.corrcoef(fser[:-1], fser[1:])[0, 1]) if len(fser) > 3 and fser.std() > 0 else float("nan")
        out["inits"][init] = dict(
            summary=summ, score_mean=float(np.nanmean(scores)) if scores else float("nan"),
            score_min=float(np.nanmin(scores)) if scores else float("nan"),
            pass_frac=float(np.mean([s < 1.5 and 3.3 <= o["d_mm"] <= 4.7 and 3.1 <= o["d_int"] <= 4.9
                                     for s, o in zip(scores, obs)])) if obs else 0.0,
            f_series_mean=float(fser.mean()) if len(fser) else float("nan"),
            f_series_sd=float(fser.std()) if len(fser) else float("nan"),
            acceptance=acc, f_lag1=lag1, n_snap=len(obs), log=log)
    e, ch = out["inits"]["empty"], out["inits"]["chain"]
    out["init_df"] = abs(e["f_series_mean"] - ch["f_series_mean"])
    out["init_dscore"] = abs(e["score_mean"] - ch["score_mean"])
    out["score_mean"] = 0.5 * (e["score_mean"] + ch["score_mean"])
    out["pass_frac"] = 0.5 * (e["pass_frac"] + ch["pass_frac"])
    out["equilibrated"] = bool(out["init_df"] < 0.03 and out["init_dscore"] < 0.75)
    return out

def stage_scan(N=64, proposals=250000, burnin=50000, points=None, label="scan"):
    calib = json.load(open(os.path.join(DATA, f"calibration_N{N}.json")))
    calib4 = calib["sprinkle_d4"]
    pts = points if points is not None else scan_points()
    jobs = [(name, c, N, proposals, burnin, calib4) for name, c in pts]
    results = []
    with ProcessPoolExecutor(max_workers=2) as ex:
        futs = {ex.submit(run_point, j): j[0] for j in jobs}
        for fut in as_completed(futs):
            r = fut.result()
            results.append(r)
            e = r["inits"]["empty"]["summary"]; ch = r["inits"]["chain"]["summary"]
            print(f"{r['name']:18s} score={r['score_mean']:.2f} pass={r['pass_frac']:.2f} "
                  f"eq={r['equilibrated']} df={r['init_df']:.3f} "
                  f"f=({e.get('f',float('nan')):.3f}/{ch.get('f',float('nan')):.3f}) "
                  f"dMM=({e.get('d_mm',float('nan')):.2f}/{ch.get('d_mm',float('nan')):.2f}) "
                  f"dint=({e.get('d_int',float('nan')):.2f}/{ch.get('d_int',float('nan')):.2f}) "
                  f"h=({e.get('height',float('nan')):.1f}/{ch.get('height',float('nan')):.1f}) "
                  f"lf=({e.get('link_frac',float('nan')):.2f}/{ch.get('link_frac',float('nan')):.2f})",
                  flush=True)
    results.sort(key=lambda r: r["score_mean"])
    json.dump(results, open(os.path.join(DATA, f"{label}_N{N}.json"), "w"), indent=1)
    with open(os.path.join(DATA, f"{label}_N{N}.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "c1", "c2", "c3", "c4", "score", "pass_frac", "equilibrated",
                    "init_df", "f_empty", "f_chain", "dmm_empty", "dmm_chain",
                    "dint_empty", "dint_chain", "h_empty", "h_chain",
                    "linkfrac_empty", "linkfrac_chain", "acc_empty", "acc_chain"])
        for r in results:
            e, ch = r["inits"]["empty"], r["inits"]["chain"]
            w.writerow([r["name"], *r["c"], r["score_mean"], r["pass_frac"], r["equilibrated"],
                        r["init_df"], e["summary"].get("f"), ch["summary"].get("f"),
                        e["summary"].get("d_mm"), ch["summary"].get("d_mm"),
                        e["summary"].get("d_int"), ch["summary"].get("d_int"),
                        e["summary"].get("height"), ch["summary"].get("height"),
                        e["summary"].get("link_frac"), ch["summary"].get("link_frac"),
                        e["acceptance"], ch["acceptance"]])
    return results

def scan2_points():
    pts = []
    for a in [0.02, 0.05, 0.10, 0.20, 0.40]:
        pts.append((f"relpen_a{a}", (-a, -a, -a, -a)))
    for a in [0.8, 1.6]:
        pts.append((f"linkstrong_a{a}", (-a, 0.0, 0.0, 0.0)))
    pts += [
        ("n2rew_1", (-0.2, 0.4, 0.0, 0.0)),
        ("n2rew_2", (-0.4, 0.4, 0.0, 0.0)),
        ("n2rew_3", (-0.8, 0.8, 0.0, 0.0)),
        ("rel_link_1", (-0.3, -0.1, -0.1, -0.1)),
        ("rel_link_2", (-0.6, -0.2, -0.2, -0.2)),
        ("rel_n2_1", (-0.3, 0.1, -0.1, -0.1)),
        ("rel_n2_2", (-0.5, 0.3, -0.2, 0.0)),
        ("negBDG2_b0.06", (0.12, -0.24, 0.12, 0.0)),
        ("negBDG2_b0.12", (0.24, -0.48, 0.24, 0.0)),
    ]
    return pts

def scan3_points():
    return [
        ("rel_link_3", (-1.2, -0.4, -0.4, -0.4)),
        ("relpen_a0.8", (-0.8, -0.8, -0.8, -0.8)),
        ("linkstrong_a3.2", (-3.2, 0.0, 0.0, 0.0)),
        ("rel_n2_3", (-1.0, 0.6, -0.4, 0.0)),
        ("rel_link_n2", (-1.2, 0.2, -0.4, -0.4)),
        ("link_n2_strong", (-1.6, 0.8, -0.4, 0.0)),
        ("relpen_n2", (-0.8, 0.0, -0.8, -0.8)),
        ("sparse_mix", (-1.0, -0.2, 0.2, -0.2)),
    ]

def scan4_points():
    return [
        ("rellink2_x1.25", (-0.75, -0.25, -0.25, -0.25)),
        ("rellink2_x1.5", (-0.9, -0.3, -0.3, -0.3)),
        ("rellink2_c2zero", (-0.6, 0.0, -0.2, -0.2)),
        ("rellink2_c2pos", (-0.6, 0.2, -0.2, -0.2)),
        ("rellink2_var", (-0.8, -0.1, -0.3, -0.3)),
        ("rellink2_linkonly2", (-0.6, -0.4, 0.0, 0.0)),
    ]

def long_points():
    return [
        ("BDG2_b0.06", (-0.12, 0.24, -0.12, 0.0)),
        ("rel_link_2", (-0.6, -0.2, -0.2, -0.2)),
        ("linkstrong_a1.6", (-1.6, 0.0, 0.0, 0.0)),
        ("sparse_mix", (-1.0, -0.2, 0.2, -0.2)),
    ]

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["exact", "calib", "scan", "calib128", "scan128", "scan2", "scan3", "scan4", "scan5", "scan6", "long"])
    args = ap.parse_args()
    if args.stage == "exact": stage_exact()
    elif args.stage == "calib": stage_calib(64, 40)
    elif args.stage == "calib128": stage_calib(128, 24)
    elif args.stage == "scan": stage_scan(64)
    elif args.stage == "scan2":
        stage_scan(64, proposals=600000, burnin=200000, points=scan2_points(), label="scan2")
    elif args.stage == "scan3":
        stage_scan(64, proposals=600000, burnin=200000, points=scan3_points(), label="scan3")
    elif args.stage == "scan4":
        stage_scan(64, proposals=1500000, burnin=500000, points=scan4_points(), label="scan4")
    elif args.stage == "scan5":
        pts=[("rellink2_x1.75",(-1.05,-0.35,-0.35,-0.35)),
             ("rellink2_x2",(-1.2,-0.4,-0.4,-0.4)),
             ("rellinkvar_x1.25",(-1.0,-0.125,-0.375,-0.375)),
             ("rellink_var2",(-0.9,-0.2,-0.4,-0.4)),
             ("rellink_var3",(-0.9,-0.1,-0.3,-0.3))]
        stage_scan(64, proposals=1500000, burnin=500000, points=pts, label="scan5")
    elif args.stage == "scan6":
        pts=[("rellink2_x1.85",(-1.11,-0.37,-0.37,-0.37)),
             ("rellink_linkmore",(-1.2,-0.25,-0.35,-0.35)),
             ("rellink_c2less",(-1.05,-0.15,-0.35,-0.35)),
             ("rellink_c34less",(-0.9,-0.35,-0.2,-0.2)),
             ("rellinkvar_x1.5",(-1.2,-0.15,-0.45,-0.45))]
        stage_scan(64, proposals=1500000, burnin=500000, points=pts, label="scan6")
    elif args.stage == "long":
        stage_scan(64, proposals=3000000, burnin=1000000, points=long_points(), label="long")
    elif args.stage == "scan128":
        # candidate points are injected by editing CANDIDATES below via env JSON
        cand = json.loads(os.environ["CANDIDATES"])
        pts = [(n, tuple(c)) for n, c in cand]
        stage_scan(128, proposals=800000, burnin=300000, points=pts, label="candidates")
