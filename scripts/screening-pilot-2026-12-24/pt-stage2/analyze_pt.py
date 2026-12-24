#!/usr/bin/env python3
"""Stage-2 PT analysis: equilibration diagnostics, MBAR/TI free energies,
branch weights (sparse f<threshold vs dense), target-replica observables
and strict pass rates P_N. Independent implementation for this pilot."""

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

def load_pt(path):
    rows = [r for r in csv.DictReader(open(path)) if all(v not in (None,"") for v in r.values())]
    for r in rows:
        for k in ["sweep", "replica", "label", "n_related", "n1", "n2", "n3", "n4", "height"]:
            r[k] = int(float(r[k]))
        for k in ["lambda", "action_unit", "ordering_fraction"]:
            r[k] = float(r[k])
    return rows

def mbar(lams, S_by_rep, iters=2000):
    """MBAR for reduced potentials u_r(x) = -lam_r * S(x).
    S_by_rep: list of arrays (samples drawn at each lambda).
    Returns dimensionless free energies F_r = -log Z_r (F_0 = 0 gauge
    via shift), and weights matrix function data for reweighting."""
    R = len(lams)
    S = np.concatenate(S_by_rep)
    N_r = np.array([len(s) for s in S_by_rep], dtype=float)
    # u_r(x_n) = -lam_r S_n ; work with shifted S for stability
    S0 = np.median(S)
    U = -np.outer(lams, S - S0)          # R x Ntot, shifted gauge
    F = np.zeros(R)
    logN = np.log(N_r)
    for _ in range(iters):
        # log denominator for each sample: logsumexp_r (logN_r + F_r - U_rn)
        M = (logN + F)[:, None] - U
        mx = M.max(axis=0)
        logden = mx + np.log(np.exp(M - mx).sum(axis=0))
        F_new = -np.array([np.log(np.exp(-U[r] - logden).sum()) for r in range(R)])
        F_new -= F_new[0]
        if np.max(np.abs(F_new - F)) < 1e-10:
            F = F_new; break
        F = F_new
    # undo gauge shift: u'_r = -lam_r (S-S0) => F'_r = F_r + lam_r S0
    F_shift = F.copy()
    F = F - lams * S0
    F = F - F[0]
    return F, S, S0, U, logN, F_shift

def mbar_expectation(lams, S_by_rep, values_by_rep, target_idx):
    """E_target[values] via MBAR weights; also effective sample size."""
    F, S, S0, U, logN, F_shift = mbar(lams, S_by_rep)
    M = (logN + F_shift)[:, None] - U
    mx = M.max(axis=0)
    logden = mx + np.log(np.exp(M - mx).sum(axis=0))
    logw = -U[target_idx] - logden
    logw -= logw.max()
    w = np.exp(logw); w /= w.sum()
    vals = np.concatenate(values_by_rep)
    ess = 1.0 / np.sum(w ** 2)
    return float(np.sum(w * vals)), float(ess), F

def analyze_run(name, N, direction):
    path = os.path.join(DATA, f"pt_n{N}_{direction}_{name}.csv")
    rows = load_pt(path)
    lams = sorted(set(r["lambda"] for r in rows))
    by_rep = {lam: [r for r in rows if r["lambda"] == lam] for lam in lams}
    out = {"init": name, "N": N, "direction": direction, "lambdas": lams,
           "per_lambda": []}
    for lam in lams:
        rr = by_rep[lam]
        f = np.array([r["ordering_fraction"] for r in rr])
        S = np.array([r["action_unit"] for r in rr])
        out["per_lambda"].append(dict(
            lam=lam, n=len(rr), f_mean=float(f.mean()), f_sd=float(f.std()),
            S_mean=float(S.mean()), S_sd=float(S.std()),
            height_mean=float(np.mean([r["height"] for r in rr]))))
    # TI: F(1)-F(0) = -int <S>_lam dlam
    Sm = np.array([p["S_mean"] for p in out["per_lambda"]])
    out["TI_dF_0_to_1"] = float(-np.trapz(Sm, lams))
    # MBAR free energies
    S_by_rep = [np.array([r["action_unit"] for r in by_rep[lam]]) for lam in lams]
    F, *_ = mbar(np.array(lams), S_by_rep)
    out["MBAR_F"] = [float(x) for x in F]
    out["MBAR_dF_0_to_1"] = float(F[-1] - F[0])
    # branch weights at target, thresholds sensitivity (direct + MBAR)
    out["branch"] = {}
    for thr in [0.20, 0.25, 0.30, 0.35]:
        ind_by_rep = [np.array([1.0 if r["ordering_fraction"] < thr else 0.0
                                for r in by_rep[lam]]) for lam in lams]
        p_direct = float(ind_by_rep[-1].mean())
        p_mbar, ess, _ = mbar_expectation(np.array(lams), S_by_rep, ind_by_rep, len(lams) - 1)
        # occupancy vs lambda and branch S means (for TI extrapolation)
        occ, s_sparse, s_dense = [], [], []
        for lam in lams:
            rr = by_rep[lam]
            sp = [r["action_unit"] for r in rr if r["ordering_fraction"] < thr]
            de = [r["action_unit"] for r in rr if r["ordering_fraction"] >= thr]
            occ.append(len(sp) / len(rr))
            s_sparse.append(float(np.mean(sp)) if sp else None)
            s_dense.append(float(np.mean(de)) if de else None)
        out["branch"][str(thr)] = dict(
            p_sparse_direct=p_direct, p_sparse_mbar=p_mbar, mbar_ess=ess,
            occupancy=occ, S_sparse=s_sparse, S_dense=s_dense)
    # target snapshots observables + pass rates
    snap_path = os.path.join(DATA, f"pt_n{N}_{direction}_{name}.snap")
    snaps = parse_snapshots(snap_path, N)
    calib = json.load(open(os.path.join(PARENT, "data", f"calibration_N{N}.json")))
    obs = [observables(A) for A in snaps]
    def pass_rate(calib_key, dmm_lo, dmm_hi, dint_lo, dint_hi):
        if not obs: return None
        ok = []
        for o in obs:
            s = score_obs(o, calib[calib_key])
            ok.append(bool(np.isfinite(s) and s < 1.5 and dmm_lo <= o["d_mm"] <= dmm_hi
                           and np.isfinite(o["d_int"]) and dint_lo <= o["d_int"] <= dint_hi))
        return float(np.mean(ok))
    def summ(key):
        vals = np.array([o[key] for o in obs], dtype=float)
        vals = vals[np.isfinite(vals)]
        return dict(mean=float(vals.mean()) if len(vals) else None,
                    sd=float(vals.std()) if len(vals) else None, n=len(vals))
    out["target_snapshots"] = dict(
        n=len(obs),
        f=summ("f"), d_mm=summ("d_mm"), d_int=summ("d_int"),
        height=summ("height"), link_frac=summ("link_frac"),
        score_d4_mean=float(np.nanmean([score_obs(o, calib["sprinkle_d4"]) for o in obs])) if obs else None,
        score_d3_mean=float(np.nanmean([score_obs(o, calib["sprinkle_d3"]) for o in obs])) if obs else None,
        P_N_d4=pass_rate("sprinkle_d4", 3.3, 4.7, 3.1, 4.9),
        P_N_d3=pass_rate("sprinkle_d3", 2.5, 3.5, 2.5, 3.7),
    )
    return out

if __name__ == "__main__":
    results = {}
    for direction in ["near4d", "near3d"]:
        for N in [64, 128]:
            for init in ["empty", "chain"]:
                key = f"{direction}_N{N}_{init}"
                try:
                    r = analyze_run(init, N, direction)
                except FileNotFoundError:
                    print("missing", key); continue
                results[key] = r
                t = r["target_snapshots"]
                b = r["branch"]["0.25"]
                print(f"{key}: TI dF={r['TI_dF_0_to_1']:.1f} MBAR dF={r['MBAR_dF_0_to_1']:.1f} "
                      f"p_sparse(f<0.25) direct={b['p_sparse_direct']:.3f} mbar={b['p_sparse_mbar']:.3g} ess={b['mbar_ess']:.0f} "
                      f"target f={t['f']['mean']:.3f} dMM={t['d_mm']['mean']:.2f} "
                      f"P_N(d4)={t['P_N_d4']} P_N(d3)={t['P_N_d3']}", flush=True)
    json.dump(results, open(os.path.join(DATA, "pt_analysis.json"), "w"), indent=1)
    print("wrote pt_analysis.json")
