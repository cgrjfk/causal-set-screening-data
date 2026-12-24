#!/usr/bin/env python3
"""Stage3 mu-umbrella analysis, same branch-TI method as stage 2.
Branches: sparse f<thr vs dense f>=thr, thr in {0.15,0.20,0.25,0.30}
(0.15 ~ manifold-like f, 0.25 = stage-2 convention).
DeltaF(0)=int_{mu*}^0 (<R>_dense-<R>_sparse) dmu, mu* from pooled
occupancy crossing 1/2; if no crossing, report occupancy bounds instead.
Also per-mu f/R, conditional sparse (f<0.15) observables from records,
and mu=0 snapshot panel + strict P_N.
SUPERSEDED METHOD: the mu-umbrella DeltaF estimator was falsified (sign-unstable across runs); DeltaF values produced by this script are audit trail only and must not be cited quantitatively. See the 'Important correction' section of the repository README.
"""

if __name__ == "__main__" and any(a in ("-h", "--help") for a in __import__("sys").argv[1:]):
    print(__doc__)
    raise SystemExit(0)
import csv, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); PARENT = os.path.dirname(HERE)
sys.path.insert(0, PARENT)
from pilot import observables, parse_snapshots, score_obs, d_mm  # noqa
DATA = os.path.join(HERE, "data")
POINTS = {"BDG4b004": ["empty", "chain", "mixed"],
          "LP1b004": ["empty", "chain", "mixed"],
          "BDG2pert0b014": ["mixed"]}

def load(name, init):
    rows = list(csv.DictReader(open(os.path.join(DATA, f"mu3_n128_{name}_{init}.csv"))))
    for r in rows:
        r["mu"] = float(r["mu"]); r["f"] = float(r["ordering_fraction"])
        r["R"] = float(r["n_related"]); r["S"] = float(r["action_unit"])
        r["height"] = float(r["height"])
        r["link_frac"] = float(r["n1"]) / r["R"] if r["R"] else float("nan")
    return rows

def interp(pts, x):
    pts = [(m, v) for m, v in pts if v is not None]
    if x <= pts[0][0]: return pts[0][1]
    if x >= pts[-1][0]: return pts[-1][1]
    for (m0, v0), (m1, v1) in zip(pts, pts[1:]):
        if m0 <= x <= m1: return v0 + (v1 - v0) * (x - m0) / (m1 - m0)

def analyze(name):
    inits = POINTS[name]
    runs = {i: load(name, i) for i in inits}
    mus = sorted(set(r["mu"] for r in runs[inits[0]]))
    out = {"point": name, "mus": mus, "per_mu": [], "branch": {}}
    for mu in mus:
        e = {"mu": mu}
        for i in inits:
            rr = [r for r in runs[i] if r["mu"] == mu]
            e[i] = dict(f=float(np.mean([r["f"] for r in rr])),
                        R=float(np.mean([r["R"] for r in rr])),
                        height=float(np.mean([r["height"] for r in rr])),
                        link_frac=float(np.mean([r["link_frac"] for r in rr])))
        pooled = [r for i in inits for r in runs[i] if r["mu"] == mu]
        sp = [r for r in pooled if r["f"] < 0.15]
        e["frac_f_lt_015"] = len(sp) / len(pooled)
        if sp:
            e["sparse_cond"] = dict(
                f=float(np.mean([r["f"] for r in sp])),
                d_mm=float(np.mean([d_mm(r["f"]) for r in sp])),
                height=float(np.mean([r["height"] for r in sp])),
                link_frac=float(np.mean([r["link_frac"] for r in sp])), n=len(sp))
        out["per_mu"].append(e)
    for thr in [0.15, 0.20, 0.25, 0.30]:
        occ, Rsp, Rde = [], [], []
        for mu in mus:
            pooled = [r for i in inits for r in runs[i] if r["mu"] == mu]
            sp = [r["R"] for r in pooled if r["f"] < thr]
            de = [r["R"] for r in pooled if r["f"] >= thr]
            occ.append(len(sp) / len(pooled))
            Rsp.append(float(np.mean(sp)) if sp else None)
            Rde.append(float(np.mean(de)) if de else None)
        mu_star = None
        for i in range(len(mus) - 1):
            if occ[i] >= 0.5 >= occ[i + 1] and occ[i] > occ[i + 1]:
                mu_star = mus[i] + (mus[i+1]-mus[i]) * (occ[i]-0.5) / (occ[i]-occ[i+1]); break
        dF = dR = None
        if mu_star is not None:
            grid = np.linspace(mu_star, 0.0, 401)
            diff = np.array([interp(list(zip(mus, Rde)), x) - interp(list(zip(mus, Rsp)), x)
                             for x in grid])
            dF = float(np.trapz(diff, grid))
            dR = float(interp(list(zip(mus, Rde)), mu_star) - interp(list(zip(mus, Rsp)), mu_star))
        out["branch"][str(thr)] = dict(occupancy=occ, mu_star=mu_star,
                                       DeltaF=dF, dR_at_mu_star=dR,
                                       occ_at_mu0=occ[mus.index(0.0)] if 0.0 in mus else None)
    calib = json.load(open(os.path.join(PARENT, "data", "calibration_N128.json")))
    out["target_mu0"] = {}
    for i in inits:
        snaps = parse_snapshots(os.path.join(DATA, f"mu3_n128_{name}_{i}.snap"), 128)
        obs = [observables(A) for A in snaps]
        def summ(k):
            v = np.array([o[k] for o in obs], float); v = v[np.isfinite(v)]
            return float(v.mean()) if len(v) else None
        def pr(ck, lo, hi, dlo, dhi):
            return float(np.mean([bool(np.isfinite(score_obs(o, calib[ck]))
                and score_obs(o, calib[ck]) < 1.5 and lo <= o["d_mm"] <= hi
                and np.isfinite(o["d_int"]) and dlo <= o["d_int"] <= dhi) for o in obs])) if obs else None
        out["target_mu0"][i] = dict(
            n_snap=len(obs), f=summ("f"), d_mm=summ("d_mm"), d_int=summ("d_int"),
            height=summ("height"), link_frac=summ("link_frac"),
            score_d4=float(np.nanmean([score_obs(o, calib["sprinkle_d4"]) for o in obs])),
            score_d3=float(np.nanmean([score_obs(o, calib["sprinkle_d3"]) for o in obs])),
            P_N_d4=pr("sprinkle_d4", 3.3, 4.7, 3.1, 4.9),
            P_N_d3=pr("sprinkle_d3", 2.5, 3.5, 2.5, 3.7))
    return out

if __name__ == "__main__":
    res = {name: analyze(name) for name in POINTS}
    json.dump(res, open(os.path.join(DATA, "mu3_analysis.json"), "w"), indent=1)
    for name, r in res.items():
        print(f"=== {name} ===")
        for e in r["per_mu"]:
            inits = POINTS[name]
            print(f" mu={e['mu']:+.3f} " + " ".join(
                f"{i}:f={e[i]['f']:.3f},h={e[i]['height']:.1f},lf={e[i]['link_frac']:.2f}"
                for i in inits) + f" frac_f<0.15={e['frac_f_lt_015']:.3f}")
        for thr, b in r["branch"].items():
            print(f" thr={thr} mu*={b['mu_star']} DeltaF={b['DeltaF']} "
                  f"dR={b['dR_at_mu_star']} occ@0={b['occ_at_mu0']}")
        for i, t in r["target_mu0"].items():
            print(f" target {i}: f={t['f']:.3f} dMM={t['d_mm']:.2f} dint={t['d_int']} "
                  f"h={t['height']:.1f} lf={t['link_frac']:.2f} sc4={t['score_d4']:.2f} "
                  f"sc3={t['score_d3']:.2f} P4={t['P_N_d4']} P3={t['P_N_d3']} nsnap={t['n_snap']}")
