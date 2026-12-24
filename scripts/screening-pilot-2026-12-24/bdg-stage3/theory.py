#!/usr/bin/env python3
"""Stage 3 theory pre-judgement: S/N^2 scaling per branch ensemble.
BDG2 unit c=(-2,4,-2,0), BDG4 unit c=(-1,9,-16,8) (constant +N dropped).
Alternating geometric c_k = -(-r)^(k-1): c=(-1, r, -r^2, r^3).
Entropy density of labelled posets ~ (ln2/4) N^2 = 0.173 N^2 (KR-dominated),
so a branch wins at N^2 scale iff S/N^2 + s_branch is maximal; manifold
branch entropy/N^2 -> 0, KR branch s~0.173."""

if __name__ == "__main__" and any(a in ("-h", "--help") for a in __import__("sys").argv[1:]):
    print(__doc__)
    raise SystemExit(0)
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from pilot import observables, sprinkling, layered, kr_bipartite, random_dag  # noqa

BDG2 = np.array([-2., 4, -2, 0]); BDG4 = np.array([-1., 9, -16, 8])
def alt(r): return np.array([-1., r, -r*r, r**3])
FAMS = {"BDG2": BDG2, "BDG4": BDG4, "alt_r1": alt(1), "alt_r2": alt(2),
        "alt_r3": alt(3), "alt_r4": alt(4), "allneg": np.array([-1.,-1,-1,-1])}

def light_obs(A):
    N = A.shape[0]; rel = int(A.sum())
    M = A.astype(np.int32) @ A.astype(np.int32)
    nk = [int(((M == k) & A).sum()) for k in range(4)]
    rank = np.ones(N, dtype=int)
    for j in range(N):
        prev = np.where(A[:, j])[0]
        if len(prev): rank[j] = 1 + rank[prev].max()
    return dict(f=2.0 * rel / (N * (N - 1)), height=int(rank.max()),
                **{f"n{k+1}": nk[k] for k in range(4)})

def stats(mats, N):
    obs = [light_obs(A) for A in mats]
    nk = np.array([[o[f"n{k}"] for k in range(1, 5)] for o in obs], float)
    out = {"f": float(np.mean([o["f"] for o in obs])),
           "nk_over_N2": (nk.mean(0) / N**2).tolist(),
           "height": float(np.mean([o["height"] for o in obs]))}
    for name, c in FAMS.items():
        S = nk @ c
        out[name] = {"S_over_N2": float(S.mean() / N**2),
                     "S_over_N": float(S.mean() / N),
                     "S_sd_over_N": float(S.std() / N)}
    return out

if __name__ == "__main__":
    rng = np.random.default_rng(20261224)
    res = {}
    for N, reps in [(64, 40), (128, 24), (256, 12), (512, 6)]:
        ens = {}
        for d in [2, 3, 4, 5]:
            ens[f"sprinkle_d{d}"] = [sprinkling(N, d, rng) for _ in range(reps)]
        for K in [2, 3, 4, 8]:
            ens[f"layered_K{K}"] = [layered(N, K)]
        ens["chain"] = [np.triu(np.ones((N, N), bool), 1)]
        ens["kr_bip_p0.5"] = [kr_bipartite(N, 0.5, rng) for _ in range(reps)]
        ens["randdag_p0.03"] = [random_dag(N, 0.03, rng) for _ in range(reps)]
        res[N] = {name: stats(mats, N) for name, mats in ens.items()}
        print(f"=== N={N} ===")
        for name, r in res[N].items():
            print(f"{name:16s} f={r['f']:.3f} h={r['height']:.1f} "
                  f"Nk/N2={['%.4f'%x for x in r['nk_over_N2']]} "
                  f"BDG2 S/N2={r['BDG2']['S_over_N2']:+.4f} S/N={r['BDG2']['S_over_N']:+.3f} | "
                  f"BDG4 S/N2={r['BDG4']['S_over_N2']:+.4f} S/N={r['BDG4']['S_over_N']:+.3f} | "
                  f"alt_r2 S/N2={r['alt_r2']['S_over_N2']:+.4f} alt_r3={r['alt_r3']['S_over_N2']:+.4f}")
    json.dump(res, open(os.path.join(HERE, "data", "theory_scaling.json"), "w"), indent=1)
