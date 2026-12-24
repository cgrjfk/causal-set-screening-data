#!/usr/bin/env python3
"""LP design of cancelling coefficients.
Scale fixed by c1=-1 (KR/layered penalty per N^2 = 0.125*beta).
Constraints: alternating signs, |c|<=25, cancellation c.v4=0 with
v4 = Nk/N^2 ratios of d4 sprinkling at N=512, competitor suppression
c.p_e<=0 for non-d4 ensembles at N=256. Objectives explored:
 (i) max sum c (chain S/N proxy, want manifold-chain gap)
 (ii) max S_manifold/N at N=128 minus sum c."""

if __name__ == "__main__" and any(a in ("-h", "--help") for a in __import__("sys").argv[1:]):
    print(__doc__)
    raise SystemExit(0)
import json, os
import numpy as np
from scipy.optimize import linprog
HERE = os.path.dirname(os.path.abspath(__file__))
th = json.load(open(os.path.join(HERE, "data", "theory_scaling.json")))
def p(N, name): return np.array(th[str(N)][name]["nk_over_N2"])
v4 = p(512, "sprinkle_d4")
comp = ["layered_K2", "layered_K3", "layered_K4", "layered_K8", "kr_bip_p0.5",
        "randdag_p0.03", "sprinkle_d2", "sprinkle_d3", "sprinkle_d5"]
A_ub = [p(256, e) for e in comp]
bounds = [(-1, -1), (0, 25), (-25, 0), (0, 25)]
for label, obj in [("max_sum_c", -np.ones(4)),
                   ("max_gap128", -(128 * p(128, "sprinkle_d4") - np.ones(4))),
                   ("max_Sman128", -128 * p(128, "sprinkle_d4"))]:
    r = linprog(obj, A_ub=np.array(A_ub), b_ub=np.zeros(len(comp)),
                A_eq=v4[None, :], b_eq=np.zeros(1), bounds=bounds, method="highs")
    print(label, "success", r.success, r.message if not r.success else "")
    if r.success:
        c = r.x
        print("  c =", np.round(c, 4), "sum c =", round(c.sum(), 4))
        for N in [64, 128, 256]:
            print(f"  N={N} S/N2:", {e: round(float(c @ p(N, e)), 5)
                  for e in ["sprinkle_d2", "sprinkle_d3", "sprinkle_d4", "sprinkle_d5",
                            "kr_bip_p0.5", "randdag_p0.03", "layered_K4"]},
                  " Sman/N=", round(float(N * c @ p(N, "sprinkle_d4")), 3))
# BDG4 rescaled to c1=-1 for comparison
c = np.array([-1., 9, -16, 8])
print("BDG4 sum c =", c.sum(), "c.v4(512) =", float(c @ v4))
for N in [64, 128, 256]:
    print(f"  N={N} S/N2:", {e: round(float(c @ p(N, e)), 5)
          for e in ["sprinkle_d2", "sprinkle_d3", "sprinkle_d4", "sprinkle_d5",
                    "kr_bip_p0.5", "randdag_p0.03", "layered_K4"]},
          " Sman/N=", round(float(N * c @ p(N, "sprinkle_d4")), 3))
