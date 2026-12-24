#!/usr/bin/env python3
"""Mu-umbrella PT DeltaF(beta) for KR (f<thr) vs dense (f>=thr) branches.
Same method as screening stages 2-3: mu ladder, empty/chain/mixed inits,
pooled occupancy crossing locates mu*, branch TI integral gives
DeltaF = F_KR - F_dense at mu=0. thr=0.45 primary, 0.40/0.50 sensitivity.
Usage: mu.py BDG4:0.4,0.6,0.8 BDG2:0.2,0.3,0.4  (all N=64,96,128)"""
import csv, json, os, subprocess, sys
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
PT = os.path.join(SCR, "pt-stage2", "pt128mu")
DATA = os.path.join(HERE, "data", "mu"); os.makedirs(DATA, exist_ok=True)
DIRS = {"BDG2": (-2.0, 4.0, -2.0, 0.0), "BDG4": (-1.0, 9.0, -16.0, 8.0)}
MUS = [round(-0.35 + 0.025 * i, 3) for i in range(27)]  # -0.35..0.50

def run_one(args):
    direction, beta, N, init = args
    tag = f"{direction}_b{beta:g}_N{N}_{init}"
    out_csv = os.path.join(DATA, tag + ".csv")
    log_path = os.path.join(DATA, tag + ".log")
    c = [beta * x for x in DIRS[direction]]
    seed = 81000 + N * 10 + int(beta * 100) + {"empty": 1, "chain": 2, "mixed": 3}[init] \
        + (0 if direction == "BDG2" else 500000)
    meta = dict(direction=direction, beta=beta, N=N, init=init, c=c,
                seed=seed, mus=MUS, sweeps=700)
    if os.path.exists(out_csv) and os.path.getsize(out_csv) > 1000:
        # Validate cache against parameters/seed via sidecar meta;
        # never silently reuse a stale cache.
        mpath = out_csv + ".meta.json"
        try:
            ok = json.load(open(mpath)) == meta
        except Exception:
            ok = False
        if ok:
            return tag, "cached"
        if os.environ.get("SCREENING_FORCE_RERUN") != "1":
            raise RuntimeError(
                f"cache {out_csv} has no matching parameter/seed meta; "
                "delete it or set SCREENING_FORCE_RERUN=1 to overwrite "
                "(refusing to reuse stale results)")
    cmd = [PT, "--n", str(N), "--c1", repr(c[0]), "--c2", repr(c[1]),
           "--c3", repr(c[2]), "--c4", repr(c[3]),
           "--lambdas", ",".join(["1"] * len(MUS)),
           "--mus", ",".join(str(m) for m in MUS),
           "--sweeps", "700", "--burnin-sweeps", "250",
           "--steps-per-sweep", "200", "--record-every", "25",
           "--snapshot-every", "0", "--init", init, "--seed", str(seed),
           "--out", out_csv]
    r = subprocess.run(cmd, capture_output=True, text=True)
    open(log_path, "w").write(r.stderr)
    if r.returncode == 0:
        json.dump(meta, open(out_csv + ".meta.json", "w"))
    if r.returncode != 0:
        raise RuntimeError(f"{tag}: {r.stderr}")
    return tag, r.stderr.strip().splitlines()[0] if r.stderr.strip() else "done"

def interp(pts, x):
    pts = [(m, v) for m, v in pts if v is not None]
    if x <= pts[0][0]: return pts[0][1]
    if x >= pts[-1][0]: return pts[-1][1]
    for (m0, v0), (m1, v1) in zip(pts, pts[1:]):
        if m0 <= x <= m1:
            return v0 + (v1 - v0) * (x - m0) / (m1 - m0)

def analyze(direction, beta, N):
    runs = {}
    for init in [i for i in ["empty","chain","mixed"] if os.path.exists(os.path.join(DATA, f"{direction}_b{beta:g}_N{N}_{i}.csv"))]:
        rows = list(csv.DictReader(open(os.path.join(
            DATA, f"{direction}_b{beta:g}_N{N}_{init}.csv"))))
        for r in rows:
            r["mu"] = float(r["mu"]); r["f"] = float(r["ordering_fraction"])
            r["R"] = float(r["n_related"]); r["h"] = float(r["height"])
        runs[init] = rows
    out = dict(direction=direction, beta=beta, N=N, mus=MUS, per_mu=[], branch={})
    for mu in MUS:
        e = {"mu": mu}
        for init, rows in runs.items():
            rr = [r for r in rows if r["mu"] == mu]
            e[init] = dict(f=float(np.mean([r["f"] for r in rr])),
                           h=float(np.mean([r["h"] for r in rr])))
        out["per_mu"].append(e)
    for thr in [0.40, 0.45, 0.50]:
        occ, Rkr, Rde = [], [], []
        for mu in MUS:
            pooled = [r for rows in runs.values() for r in rows if r["mu"] == mu]
            kr = [r["R"] for r in pooled if r["f"] < thr]
            de = [r["R"] for r in pooled if r["f"] >= thr]
            occ.append(len(kr) / len(pooled))
            Rkr.append(float(np.mean(kr)) if kr else None)
            Rde.append(float(np.mean(de)) if de else None)
        mu_star = None
        for i in range(len(MUS) - 1):
            if occ[i] >= 0.5 >= occ[i + 1] and occ[i] > occ[i + 1]:
                mu_star = MUS[i] + 0.025 * (occ[i] - 0.5) / (occ[i] - occ[i + 1])
                break
        dF = dR = None
        if mu_star is not None:
            grid = np.linspace(mu_star, 0.0, 401)
            diff = np.array([interp(list(zip(MUS, Rde)), x)
                             - interp(list(zip(MUS, Rkr)), x) for x in grid])
            dF = float(np.trapz(diff, grid))
            dR = float(interp(list(zip(MUS, Rde)), mu_star)
                       - interp(list(zip(MUS, Rkr)), mu_star))
        # interface swap acceptance from mixed log
        out["branch"][str(thr)] = dict(occupancy=occ, mu_star=mu_star,
                                       DeltaF=dF, dR_at_mu_star=dR,
                                       occ_at_mu0=occ[MUS.index(0.0)])
    # swap acceptance / roundtrips from logs
    out["logs"] = {}
    for init in runs:
        txt = open(os.path.join(DATA, f"{direction}_b{beta:g}_N{N}_{init}.log")).read()
        out["logs"][init] = txt.strip().splitlines()
    return out

if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(
        description="Mu-umbrella PT DeltaF runs (method superseded; "
                    "see README correction). Specs like BDG4:0.4,0.6,0.8.")
    ap.add_argument("specs", nargs="+", metavar="DIR:betas",
                    help="e.g. BDG4:0.4,0.6,0.8 BDG2:0.2,0.3,0.4")
    args = ap.parse_args()
    points = []
    for spec in args.specs:
        direction, betas = spec.split(":")
        for b in betas.split(","):
            for N in (64, 96, 128):
                points.append((direction, float(b), N))
    jobs = [(d, b, N, init) for d, b, N in points
            for init in ("mixed",)]
    print(f"{len(points)} points, {len(jobs)} runs", flush=True)
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(run_one, j): j for j in jobs}
        for fut in as_completed(futs):
            print(fut.result(), flush=True)
    res = [analyze(d, b, N) for d, b, N in points]
    with open(os.path.join(DATA, "mu_analysis.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    for r in res:
        b = r["branch"]["0.45"]
        print(r["direction"], "beta", r["beta"], "N", r["N"],
              "mu*", b["mu_star"], "DeltaF", b["DeltaF"],
              "occ@0", round(b["occ_at_mu0"], 3))
    print("MU_DONE")
