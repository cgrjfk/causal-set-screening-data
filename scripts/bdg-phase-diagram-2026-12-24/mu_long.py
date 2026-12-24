#!/usr/bin/env python3
"""Long mixed-init mu-umbrella runs: boundary migration needs long runs
(short 700-sweep runs pin interface near mu=0; stage-3 1500-sweep runs
moved it to mu~-0.09 for BDG4 beta=0.04 N=128). mu in [-0.20,0.15]
step 0.025 (15 replicas), 3000 sweeps, burn 1000, record every 50.
Points: BDG4 beta .01/.02/.04, BDG2 beta .04/.07/.10, N=64/96/128."""
import csv, json, os, subprocess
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
DATA = os.path.join(HERE, "data", "mu_long"); os.makedirs(DATA, exist_ok=True)
DIRS = {"BDG2": (-2.0, 4.0, -2.0, 0.0), "BDG4": (-1.0, 9.0, -16.0, 8.0)}
MUS = [round(-0.20 + 0.025 * i, 3) for i in range(15)]
POINTS = [(d, b, N) for d, bs in [("BDG4", [0.01, 0.02, 0.04]),
                                  ("BDG2", [0.04, 0.07, 0.10])]
          for b in bs for N in (64, 96, 128)]

def run_one(args):
    direction, beta, N = args
    tag = f"{direction}_b{beta:g}_N{N}_mixed"
    out_csv = os.path.join(DATA, tag + ".csv")
    c = [beta * x for x in DIRS[direction]]
    seed = 91000 + N * 10 + int(beta * 100) + (0 if direction == "BDG2" else 500000)
    meta = dict(direction=direction, beta=beta, N=N, c=c, seed=seed,
                mus=MUS, sweeps=3000)
    if os.path.exists(out_csv) and sum(1 for _ in open(out_csv)) >= 601:
        # Validate cache against parameters/seed via sidecar meta;
        # never silently reuse a stale cache.
        try:
            ok = json.load(open(out_csv + ".meta.json")) == meta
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
           "--sweeps", "3000", "--burnin-sweeps", "1000",
           "--steps-per-sweep", "200", "--record-every", "50",
           "--snapshot-every", "0", "--init", "mixed", "--seed", str(seed),
           "--out", out_csv]
    r = subprocess.run(cmd, capture_output=True, text=True)
    open(os.path.join(DATA, tag + ".log"), "w").write(r.stderr)
    if r.returncode == 0:
        json.dump(meta, open(out_csv + ".meta.json", "w"))
    if r.returncode != 0:
        raise RuntimeError(f"{tag}: {r.stderr}")
    return tag, r.stderr.strip().splitlines()[0]

def interp(pts, x):
    pts = [(m, v) for m, v in pts if v is not None]
    if x <= pts[0][0]: return pts[0][1]
    if x >= pts[-1][0]: return pts[-1][1]
    for (m0, v0), (m1, v1) in zip(pts, pts[1:]):
        if m0 <= x <= m1:
            return v0 + (v1 - v0) * (x - m0) / (m1 - m0)

def analyze(direction, beta, N):
    rows = list(csv.DictReader(open(os.path.join(
        DATA, f"{direction}_b{beta:g}_N{N}_mixed.csv"))))
    for r in rows:
        r["mu"] = float(r["mu"]); r["f"] = float(r["ordering_fraction"])
        r["R"] = float(r["n_related"]); r["sweep"] = int(r["sweep"])
    sweeps = sorted(set(r["sweep"] for r in rows))
    mid = sweeps[len(sweeps) // 2]
    out = dict(direction=direction, beta=beta, N=N, mus=MUS, branch={},
               per_mu_f=[float(np.mean([r["f"] for r in rows if r["mu"] == mu]))
                         for mu in MUS])
    for thr in [0.25, 0.40, 0.45, 0.50]:
        for label, sel in [("all", rows),
                           ("first_half", [r for r in rows if r["sweep"] <= mid]),
                           ("second_half", [r for r in rows if r["sweep"] > mid])]:
            occ, Rkr, Rde = [], [], []
            for mu in MUS:
                p = [r for r in sel if r["mu"] == mu]
                kr = [r["R"] for r in p if r["f"] < thr]
                de = [r["R"] for r in p if r["f"] >= thr]
                occ.append(len(kr) / len(p) if p else None)
                Rkr.append(float(np.mean(kr)) if kr else None)
                Rde.append(float(np.mean(de)) if de else None)
            mu_star = None
            for i in range(len(MUS) - 1):
                if occ[i] is not None and occ[i + 1] is not None and \
                        occ[i] >= 0.5 >= occ[i + 1] and occ[i] > occ[i + 1]:
                    mu_star = MUS[i] + 0.025 * (occ[i] - 0.5) / (occ[i] - occ[i + 1])
                    break
            dF = None
            if mu_star is not None:
                grid = np.linspace(mu_star, 0.0, 401)
                diff = np.array([interp(list(zip(MUS, Rde)), x)
                                 - interp(list(zip(MUS, Rkr)), x) for x in grid])
                dF = float(np.trapz(diff, grid))
            out["branch"].setdefault(str(thr), {})[label] = dict(
                occupancy=occ, mu_star=mu_star, DeltaF=dF,
                occ_at_mu0=occ[MUS.index(0.0)])
    out["log"] = open(os.path.join(
        DATA, f"{direction}_b{beta:g}_N{N}_mixed.log")).read().strip().splitlines()
    return out

if __name__ == "__main__":
    import argparse
    argparse.ArgumentParser(
        description="Long mixed-init mu-umbrella runs at fixed points "
                    "(method superseded; see README correction).").parse_args()
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(run_one, p): p for p in POINTS}
        for fut in as_completed(futs):
            print(fut.result(), flush=True)
    res = [analyze(*p) for p in POINTS]
    json.dump(res, open(os.path.join(DATA, "mu_long_analysis.json"), "w"), indent=1)
    for r in res:
        b = r["branch"]["0.45"]["all"]; b2 = r["branch"]["0.45"]["second_half"]
        print(r["direction"], r["beta"], "N", r["N"], "mu*", b["mu_star"],
              "dF", None if b["DeltaF"] is None else round(b["DeltaF"], 1),
              "| 2nd half mu*", b2["mu_star"],
              "dF", None if b2["DeltaF"] is None else round(b2["DeltaF"], 1))
    print("MU_LONG_DONE")
