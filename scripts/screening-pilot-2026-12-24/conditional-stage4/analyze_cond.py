#!/usr/bin/env python3
"""Stage 4 conditional-ensemble analysis.
MBAR reweighting of mu-umbrella PT snapshots to uniform conditional
distribution on an f-window; panel observables vs sprinkling calibration.
Independent implementation for this stage (2026-12-24), reusing the
observable definitions of pilot.py by import (same directory tree)."""

if __name__ == "__main__" and any(a in ("-h", "--help") for a in __import__("sys").argv[1:]):
    print(__doc__)
    raise SystemExit(0)
import csv, json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
sys.path.insert(0, os.path.dirname(HERE))
from pilot import observables, sprinkling, kr_bipartite, random_dag, score_obs, SD_FLOOR

OBS = ["f", "d_mm", "d_int", "height", "width", "width_frac", "link_frac", "nonlocal_"]

def parse_snaps_all(path, N):
    """SNAP sweep replica mu rel, then N rows. Returns list of dicts."""
    out = []
    with open(path) as fh:
        lines = [ln.rstrip("\n") for ln in fh if ln.strip()]
    i = 0
    while i < len(lines):
        if lines[i].startswith("SNAP"):
            parts = lines[i].split()
            sweep, rep = int(parts[1]), int(parts[2])
            mu, rel = float(parts[3]), int(parts[4])
            rows = lines[i + 1:i + 1 + N]
            if len(rows) == N and all(len(r) == N for r in rows):
                A = np.array([[c == "1" for c in r] for r in rows])
                out.append(dict(sweep=sweep, replica=rep, mu=mu, rel=rel, A=A))
            i += 1 + N
        else:
            i += 1
    return out

def mbar_free_energies(mus, rels, counts, iters=10000, tol=1e-12):
    """Samples from p_r(x) propto exp(mu_r * R(x)) (c=0 uniform base).
    Returns dimensionless free energies F_r = -ln Z_r (F_0=0 gauge via
    iteration), using MBAR self-consistency on the sufficient statistic R."""
    mus = np.asarray(mus, float); rels = np.asarray(rels, float)
    counts = np.asarray(counts, float)
    # u_r(x) = -mu_r R ; MBAR: exp(-F_i) = sum_n exp(-u_i(x_n)) / sum_k N_k exp(F_k - u_k(x_n))
    U = -np.outer(rels, mus)          # (n_samples, R) reduced potentials
    F = np.zeros(len(mus))
    logN = np.log(counts)
    for _ in range(iters):
        # log denom_n = logsumexp_k (logN_k + F_k - U[n,k])
        M = (logN + F)[None, :] - U
        mx = M.max(axis=1, keepdims=True)
        logden = (mx[:, 0] + np.log(np.exp(M - mx).sum(axis=1)))
        # -F_i = logsumexp_n (-U[n,i] - logden_n)
        L = -U - logden[:, None]
        mx2 = L.max(axis=0)
        Fnew = -(mx2 + np.log(np.exp(L - mx2).sum(axis=0)))
        Fnew -= Fnew[0] - F[0]  # keep gauge stable-ish; final shift below
        if np.max(np.abs(Fnew - F)) < tol:
            F = Fnew; break
        F = Fnew
    F = F - F[0]
    return F, U

def window_weights(mus, rels, counts, F, U, rel_lo, rel_hi):
    """Weights for target uniform-on-window distribution.
    w_n propto 1_window(R_n) / sum_k N_k exp(F_k - u_k(x_n))."""
    logN = np.log(np.asarray(counts, float))
    M = (logN + F)[None, :] - U
    mx = M.max(axis=1, keepdims=True)
    logden = mx[:, 0] + np.log(np.exp(M - mx).sum(axis=1))
    inside = (rels >= rel_lo) & (rels <= rel_hi)
    logw = np.where(inside, -logden, -np.inf)
    logw -= logw[np.isfinite(logw)].max()
    w = np.exp(logw)
    w /= w.sum()
    ess = 1.0 / np.sum(w ** 2)
    return w, ess, int(inside.sum())

def wquantile(vals, w, qs):
    idx = np.argsort(vals); v = np.asarray(vals)[idx]; ww = np.asarray(w)[idx]
    cw = np.cumsum(ww); cw /= cw[-1]
    return [float(np.interp(q, cw, v)) for q in qs]

def summarize_weighted(obs_list, w, calib_by_d):
    out = {}
    for k in OBS:
        vals = np.array([o[k] for o in obs_list], float)
        m = np.isfinite(vals)
        if m.sum() < 5:
            out[k] = dict(mean=float("nan"), sd=float("nan"), q10=float("nan"), q25=float("nan"), median=float("nan"), q75=float("nan"), q90=float("nan"), frac_finite=float(m.mean())); continue
        vv, ww = vals[m], w[m]; ww = ww / ww.sum()
        mean = float((ww * vv).sum())
        sd = float(math.sqrt((ww * (vv - mean) ** 2).sum()))
        q = wquantile(vv, ww, [0.1, 0.25, 0.5, 0.75, 0.9])
        out[k] = dict(mean=mean, sd=sd, q10=q[0], q25=q[1], median=q[2], q75=q[3], q90=q[4],
                      frac_finite=float(m.mean()))
    for d, calib in calib_by_d.items():
        scores = np.array([score_obs(o, calib) for o in obs_list])
        m = np.isfinite(scores)
        vv, ww = scores[m], w[m]; ww = ww / ww.sum()
        q = wquantile(vv, ww, [0.1, 0.25, 0.5, 0.75, 0.9])
        out[f"score_d{d}"] = dict(mean=float((ww * vv).sum()), median=q[2],
                                   q10=q[0], q25=q[1], q75=q[3], q90=q[4])
    # strict pass (d4 criteria, same as previous stages)
    scores4 = np.array([score_obs(o, calib_by_d[4]) for o in obs_list])
    passed = np.array([bool(np.isfinite(s) and s < 1.5 and 3.3 <= o["d_mm"] <= 4.7
                            and np.isfinite(o["d_int"]) and 3.1 <= o["d_int"] <= 4.9)
                       for s, o in zip(scores4, obs_list)])
    out["strict_pass_frac"] = float((w * passed).sum())
    out["strict_pass_frac_unweighted_inwindow"] = None
    return out

def calibration(N, reps=60, seed0=20261224):
    rng = np.random.default_rng(seed0 + N)
    ens = {}
    for d in [2, 3, 4, 5]:
        ens[f"sprinkle_d{d}"] = [sprinkling(N, d, rng) for _ in range(reps)]
    ens["kr_bip_p0.5"] = [kr_bipartite(N, 0.5, rng) for _ in range(reps)]
    # random DAG tuned to f~0.09: scan p, pick closest mean f
    best = None
    for p in [0.008, 0.01, 0.012, 0.015, 0.018, 0.02, 0.025, 0.03]:
        mats = [random_dag(N, p, rng) for _ in range(20)]
        mf = np.mean([2 * A.sum() / (N * (N - 1)) for A in mats])
        if best is None or abs(mf - 0.09) < abs(best[1] - 0.09):
            best = (p, mf)
    p_tuned = best[0]
    ens[f"randdag_tuned_p{p_tuned}"] = [random_dag(N, p_tuned, rng) for _ in range(reps)]
    # KR with p tuned to f~0.09: f = p/2 approx (half x half pairs) -> p=0.18
    ens["kr_bip_p0.18"] = [kr_bipartite(N, 0.18, rng) for _ in range(reps)]
    out = {}
    obs_by = {}
    for name, mats in ens.items():
        obs = [observables(A) for A in mats]
        obs_by[name] = obs
        summ = {}
        for k in OBS + ["a1", "a2", "a3", "a4"]:
            vals = np.array([o[k] for o in obs], float); vals = vals[np.isfinite(vals)]
            summ[k] = float(vals.mean()) if len(vals) else float("nan")
            summ[k + "_sd"] = float(vals.std(ddof=1)) if len(vals) > 1 else 0.0
            summ[k + "_median"] = float(np.median(vals)) if len(vals) else float("nan")
        out[name] = summ
    calib_by_d = {d: out[f"sprinkle_d{d}"] for d in [2, 3, 4, 5]}
    # score of each calibration ensemble vs d4 (unweighted distribution)
    for name, obs in obs_by.items():
        w = np.ones(len(obs)) / len(obs)
        s = summarize_weighted(obs, w, calib_by_d)
        out[name]["score_d4_median"] = s["score_d4"]["median"]
        out[name]["strict_pass_frac"] = s["strict_pass_frac"]
    return out, calib_by_d

def analyze_run(tag, N, calib_by_d):
    snaps = parse_snaps_all(os.path.join(DATA, f"{tag}.snap"), N)
    mus_sorted = sorted(set(s["mu"] for s in snaps), reverse=True)  # 0 -> negative
    counts = [sum(1 for s in snaps if s["mu"] == mu) for mu in mus_sorted]
    rels = np.array([s["rel"] for s in snaps], float)
    F, U = mbar_free_energies(mus_sorted, rels, counts)
    pairs = N * (N - 1) / 2
    obs = [observables(s["A"]) for s in snaps]
    # sanity: rel from snapshot header vs observables
    assert all(abs(o["rel"] - s["rel"]) == 0 for o, s in zip(obs, snaps))
    result = dict(tag=tag, N=N, mus=mus_sorted, counts=counts,
                  F=[float(x) for x in F], n_snaps=len(snaps), windows={})
    # per-mu mean f (raw) for mu* interpolation
    result["mean_f_by_mu"] = [
        float(np.mean([o["f"] for o, s in zip(obs, snaps) if s["mu"] == mu]))
        for mu in mus_sorted]
    for wname, (flo, fhi) in dict(W0_narrow=(0.085, 0.095), W1_main=(0.08, 0.10),
                                  W2_wide=(0.07, 0.11)).items():
        w, ess, nin = window_weights(mus_sorted, rels, counts, F, U,
                                     flo * pairs, fhi * pairs)
        summ = summarize_weighted(obs, w, calib_by_d)
        summ["ess"] = float(ess); summ["n_in_window_raw"] = nin
        result["windows"][wname] = summ
    return result

if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "calib":
        for N in [64, 128]:
            out, _ = calibration(N)
            json.dump(out, open(os.path.join(DATA, f"calibration_stage4_N{N}.json"), "w"), indent=1)
            for name, r in out.items():
                print(f"N={N} {name:22s} f={r['f']:.3f} dMM={r['d_mm']:.2f} dint={r['d_int']:.2f} "
                      f"h={r['height']:.1f} lf={r['link_frac']:.3f} wf={r['width_frac']:.3f} "
                      f"score_d4_med={r['score_d4_median']:.2f} pass={r['strict_pass_frac']:.2f}")
    elif cmd == "coarse":
        for N in [64, 128]:
            rows = list(csv.DictReader(open(os.path.join(DATA, f"coarse_n{N}.csv"))))
            mus = sorted(set(float(r["mu"]) for r in rows), reverse=True)
            print(f"N={N} coarse mu scan (mixed init):")
            for mu in mus:
                fs = [float(r["ordering_fraction"]) for r in rows if float(r["mu"]) == mu]
                hs = [float(r["height"]) for r in rows if float(r["mu"]) == mu]
                print(f"  mu={mu:+.3f} <f>={np.mean(fs):.4f} sd={np.std(fs):.4f} <h>={np.mean(hs):.1f} n={len(fs)}")
    elif cmd == "run":
        tag, N = sys.argv[2], int(sys.argv[3])
        calib = json.load(open(os.path.join(DATA, f"calibration_stage4_N{N}.json")))
        calib_by_d = {d: calib[f"sprinkle_d{d}"] for d in [2, 3, 4, 5]}
        res = analyze_run(tag, N, calib_by_d)
        json.dump(res, open(os.path.join(DATA, f"{tag}_analysis.json"), "w"), indent=1)
        print(tag, "mus", res["mus"], "counts", res["counts"])
        print("mean_f_by_mu", [round(x, 4) for x in res["mean_f_by_mu"]])
        print("F", [round(x, 2) for x in res["F"]])
        for wn, s in res["windows"].items():
            print(f"{wn}: ESS={s['ess']:.0f} nin={s['n_in_window_raw']} pass={s['strict_pass_frac']:.3f} "
                  f"score_d4_med={s['score_d4']['median']:.2f} d_int_med={s['d_int']['median']:.2f} "
                  f"h_med={s['height']['median']:.1f} lf_med={s['link_frac']['median']:.3f} "
                  f"dmm_med={s['d_mm']['median']:.2f} wf_med={s['width_frac']['median']:.3f}")

    elif cmd == "win":
        tag, N = sys.argv[2], int(sys.argv[3])
        calib = json.load(open(os.path.join(DATA, f"calibration_stage4_N{N}.json")))
        calib_by_d = {d: calib[f"sprinkle_d{d}"] for d in [2, 3, 4, 5]}
        snaps = parse_snaps_all(os.path.join(DATA, f"{tag}.snap"), N)
        obs = [observables(s["A"]) for s in snaps]
        w = np.ones(len(obs)) / len(obs)
        summ = summarize_weighted(obs, w, calib_by_d)
        summ["n_snaps"] = len(obs)
        # split-half stability (first vs second half of snapshots by sweep)
        half = len(obs) // 2
        for name, part in [("first_half", obs[:half]), ("second_half", obs[half:])]:
            ww = np.ones(len(part)) / len(part)
            ss = summarize_weighted(part, ww, calib_by_d)
            summ[name] = {k: ss[k] for k in ["f", "d_int", "height", "link_frac", "score_d4", "strict_pass_frac"]}
        json.dump(summ, open(os.path.join(DATA, f"{tag}_analysis.json"), "w"), indent=1)
        print(f"{tag}: n={len(obs)} f_med={summ['f']['median']:.4f} f_mean={summ['f']['mean']:.4f} "
              f"dmm_med={summ['d_mm']['median']:.2f} dint_med={summ['d_int']['median']:.2f} "
              f"dint_fracfinite={summ['d_int']['frac_finite']:.2f} h_med={summ['height']['median']:.1f} "
              f"lf_med={summ['link_frac']['median']:.3f} wf_med={summ['width_frac']['median']:.3f} "
              f"score_d4_med={summ['score_d4']['median']:.2f} score_d3_med={summ['score_d3']['median']:.2f} "
              f"pass={summ['strict_pass_frac']:.3f}")
