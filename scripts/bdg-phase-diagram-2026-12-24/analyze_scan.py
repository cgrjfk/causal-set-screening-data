#!/usr/bin/env python3
"""Phase classification + fluctuation observables from scan series."""

if __name__ == "__main__" and any(a in ("-h", "--help") for a in __import__("sys").argv[1:]):
    print(__doc__)
    raise SystemExit(0)
import csv, glob, json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
SCAN = os.path.join(HERE, "data", "scan")

def classify(f, h, lf, dint_defined):
    """Branch-level phase label (coarse branch naming only).

    NOTE: this is NOT the manuscript's manifoldlikeness panel
    (d_int + height + link fraction, finite d_int mandatory, d_mid
    held out). It only names the two metastable branches for the
    phase-diagram table, using f and height, which separate the
    branches cleanly; lf and dint_defined are recorded in the output
    rows for inspection but intentionally not used here, so branch
    labels cannot be mistaken for a manifoldlikeness verdict.
    """
    if f >= 0.55 and h >= 8:
        return "dense/layered"
    if h <= 3.2 and f < 0.40:
        return "entropy/KR"
    if f < 0.45 and h <= 6:
        return "entropy-deformed/layered-sparse"
    return "intermediate"

rows = []
for path in sorted(glob.glob(os.path.join(SCAN, "*.json"))):
    r = json.load(open(path))
    beta, N = r["beta"], r["N"]
    for init in ("empty", "chain"):
        series = list(csv.DictReader(open(os.path.join(
            SCAN, f"{r['direction']}_b{beta:g}_N{N}_{init}.csv"))))
        f = np.array([float(x["ordering_fraction"]) for x in series])
        act = np.array([float(x["action"]) for x in series])
        # specific-heat proxy C = Var(beta*S_unit) = Var(action); per element
        C = float(np.var(act) / N) if beta > 0 else 0.0
        chi_f = float(N * np.var(f))
        e = r["inits"][init]
        p = e["panel"]
        lf = p.get("link_frac", {}).get("mean")
        dint_frac = p.get("d_int", {}).get("frac_defined", 0)
        rows.append(dict(
            direction=r["direction"], beta=beta, N=N, init=init,
            f=e["f_mean"], f_sd=float(f.std()), height=e["height_mean"],
            acceptance=e["acceptance"], equilibrated=r["equilibrated"],
            init_df=r["init_df"], C_per_N=C, chi_f=chi_f,
            Sunit_per_N2=(e["Sunit_mean"] / N**2 if e["Sunit_mean"] is not None else None),
            panel={k: v.get("mean") for k, v in p.items() if isinstance(v, dict)},
            d_int_frac_defined=dint_frac,
            phase=classify(e["f_mean"], e["height_mean"], lf, dint_frac)))
json.dump(rows, open(os.path.join(HERE, "data", "scan_summary.json"), "w"), indent=1)
for d in ("BDG2", "BDG4"):
    for N in (64, 96, 128):
        print(f"\n{d} N={N}")
        for r in sorted([x for x in rows if x["direction"] == d and x["N"] == N
                         and x["init"] == "empty"], key=lambda x: x["beta"]):
            c = [x for x in rows if x["direction"] == d and x["N"] == N
                 and x["beta"] == r["beta"] and x["init"] == "chain"][0]
            print(f"b={r['beta']:5g} empty {r['phase']:32s} f={r['f']:.3f} h={r['height']:.1f} "
                  f"C/N={r['C_per_N']:.2f} | chain {c['phase']:16s} f={c['f']:.3f} "
                  f"h={c['height']:.1f} C/N={c['C_per_N']:.2f} acc={r['acceptance']:.2f}/{c['acceptance']:.2f}")
