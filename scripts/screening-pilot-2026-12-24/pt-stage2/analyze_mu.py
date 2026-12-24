#!/usr/bin/env python3
"""Mu-umbrella PT analysis.
Weight exp(S_unit + mu * n_related) at fixed target coefficients.
Branch definition (pre-declared): sparse = f < thr, dense = f >= thr,
thr sensitivity 0.20/0.25/0.30/0.35.
DeltaF(mu) = F_sparse(mu) - F_dense(mu); dDeltaF/dmu = <R>_dense - <R>_sparse.
Equilibrium <R>(mu) from branch occupancy; transition mu* where occupancy
crosses 1/2 (hysteresis interval from empty/chain inits). Then
DeltaF(0) = integral_{mu*}^0 (<R>_dense - <R>_sparse) dmu
using branch-restricted R means pooled over inits (metastable branch samples).
Error dominated by mu* location: dDeltaF ~ (<R>_de-<R>_sp) * dmu*.

SUPERSEDED METHOD: the mu-umbrella DeltaF estimator was falsified (sign-unstable across runs); DeltaF values produced by this script are audit trail only and must not be cited quantitatively. See the 'Important correction' section of the repository README.
"""

if __name__ == "__main__" and any(a in ("-h", "--help") for a in __import__("sys").argv[1:]):
    print(__doc__)
    raise SystemExit(0)
import csv, json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PARENT = os.path.dirname(HERE)
sys.path.insert(0, PARENT)
from pilot import observables, parse_snapshots, score_obs  # noqa: E402
DATA = os.path.join(HERE, "data")

def load(path):
    rows = list(csv.DictReader(open(path)))
    for r in rows:
        r["mu"] = float(r["mu"]); r["f"] = float(r["ordering_fraction"])
        r["R"] = float(r["n_related"]); r["S"] = float(r["action_unit"])
    return rows

def analyze(direction, N):
    runs = {}
    for init in ["empty", "chain"]:
        runs[init] = load(os.path.join(DATA, f"mu_n{N}_{direction}_{init}.csv"))
    mus = sorted(set(r["mu"] for r in runs["empty"]))
    out = {"direction": direction, "N": N, "mus": mus, "per_mu": []}
    for mu in mus:
        entry = {"mu": mu}
        for init in ["empty", "chain"]:
            rr = [r for r in runs[init] if r["mu"] == mu]
            entry[init] = dict(
                n=len(rr), f_mean=float(np.mean([r["f"] for r in rr])),
                R_mean=float(np.mean([r["R"] for r in rr])),
                S_mean=float(np.mean([r["S"] for r in rr])))
        out["per_mu"].append(entry)
    out["branch"] = {}
    for thr in [0.20, 0.25, 0.30, 0.35]:
        occ, Rsp, Rde, nsp, nde = [], [], [], [], []
        occ_e, occ_c = [], []
        for mu in mus:
            pooled = [r for init in ["empty", "chain"] for r in runs[init] if r["mu"] == mu]
            sp = [r["R"] for r in pooled if r["f"] < thr]
            de = [r["R"] for r in pooled if r["f"] >= thr]
            occ.append(len(sp) / len(pooled))
            Rsp.append(float(np.mean(sp)) if sp else None)
            Rde.append(float(np.mean(de)) if de else None)
            nsp.append(len(sp)); nde.append(len(de))
            for init, occx in [("empty", occ_e), ("chain", occ_c)]:
                rr = [r for r in runs[init] if r["mu"] == mu]
                occx.append(float(np.mean([r["f"] < thr for r in rr])))
        # transition mu*: pooled occupancy crossing 0.5 (occupancy falls with mu)
        mu_star = None
        for i in range(len(mus) - 1):
            if occ[i] >= 0.5 >= occ[i + 1] and occ[i] > occ[i + 1]:
                mu_star = mus[i] + (mus[i + 1] - mus[i]) * (occ[i] - 0.5) / (occ[i] - occ[i + 1])
                break
        # DeltaF(0) integral from mu* to 0 of (Rde-Rsp); branch means
        # interpolated/extrapolated constant outside sampled branch range
        def interp(vals, x):
            pts = [(m, v) for m, v in zip(mus, vals) if v is not None]
            if not pts: return None
            if x <= pts[0][0]: return pts[0][1]
            if x >= pts[-1][0]: return pts[-1][1]
            for (m0, v0), (m1, v1) in zip(pts, pts[1:]):
                if m0 <= x <= m1: return v0 + (v1 - v0) * (x - m0) / (m1 - m0)
        dF = None; dR_at_star = None
        if mu_star is not None:
            grid = np.linspace(mu_star, 0.0, 401)
            diff = np.array([interp(Rde, x) - interp(Rsp, x) for x in grid])
            dF = float(np.trapz(diff, grid))
            dR_at_star = float(interp(Rde, mu_star) - interp(Rsp, mu_star))
        out["branch"][str(thr)] = dict(
            occupancy_pooled=occ, occupancy_empty=occ_e, occupancy_chain=occ_c,
            R_sparse=Rsp, R_dense=Rde, n_sparse=nsp, n_dense=nde,
            mu_star=mu_star, DeltaF_sparse_minus_dense_at_0=dF,
            dR_at_mu_star=dR_at_star,
            p_sparse_at_0=(float(1.0 / (1.0 + math.exp(dF))) if dF is not None and abs(dF) < 700 else
                           (0.0 if (dF or 0) > 0 else 1.0)) if dF is not None else None)
    # target (mu=0) snapshots, both inits
    calib = json.load(open(os.path.join(PARENT, "data", f"calibration_N{N}.json")))
    out["target"] = {}
    for init in ["empty", "chain"]:
        snaps = parse_snapshots(os.path.join(DATA, f"mu_n{N}_{direction}_{init}.snap"), N)
        obs = [observables(A) for A in snaps]
        def summ(k):
            v = np.array([o[k] for o in obs], dtype=float); v = v[np.isfinite(v)]
            return dict(mean=float(v.mean()) if len(v) else None,
                        sd=float(v.std()) if len(v) else None, n=len(v))
        def pr(ck, lo, hi, dlo, dhi):
            if not obs: return None
            return float(np.mean([bool(np.isfinite(score_obs(o, calib[ck])) and
                                        score_obs(o, calib[ck]) < 1.5 and lo <= o["d_mm"] <= hi
                                        and np.isfinite(o["d_int"]) and dlo <= o["d_int"] <= dhi)
                                  for o in obs]))
        out["target"][init] = dict(
            n_snap=len(obs), f=summ("f"), d_mm=summ("d_mm"), d_int=summ("d_int"),
            height=summ("height"), link_frac=summ("link_frac"),
            score_d4=float(np.nanmean([score_obs(o, calib["sprinkle_d4"]) for o in obs])) if obs else None,
            score_d3=float(np.nanmean([score_obs(o, calib["sprinkle_d3"]) for o in obs])) if obs else None,
            P_N_d4=pr("sprinkle_d4", 3.3, 4.7, 3.1, 4.9),
            P_N_d3=pr("sprinkle_d3", 2.5, 3.5, 2.5, 3.7))
    return out

if __name__ == "__main__":
    results = {}
    for direction in ["near4d", "near3d"]:
        for N in [64, 128]:
            key = f"{direction}_N{N}"
            try:
                r = analyze(direction, N)
            except FileNotFoundError as e:
                print("missing", key, e); continue
            results[key] = r
            for thr in ["0.2", "0.25", "0.3", "0.35"]:
                b = r["branch"][thr]
                print(f"{key} thr={thr} mu*={b['mu_star']} DeltaF(0)={b['DeltaF_sparse_minus_dense_at_0']} "
                      f"p_sparse={b['p_sparse_at_0']}")
            for init in ["empty", "chain"]:
                t = r["target"][init]
                print(f"  target {init}: f={t['f']['mean']:.3f} dMM={t['d_mm']['mean']:.2f} "
                      f"dint={t['d_int']['mean']} h={t['height']['mean']:.1f} lf={t['link_frac']['mean']:.2f} "
                      f"PNd4={t['P_N_d4']} PNd3={t['P_N_d3']} score4={t['score_d4']:.2f} score3={t['score_d3']:.2f}")
    json.dump(results, open(os.path.join(DATA, "mu_analysis.json"), "w"), indent=1)
    print("wrote mu_analysis.json")
