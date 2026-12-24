#!/usr/bin/env python3
"""Dimension estimators for causal sets: spectral dimension + panel observables.
Reuses pilot.py observables/sprinkling (independent screening implementation).
"""
import os, sys, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
# pilot.py lives beside this file (top-level copy) or in the dated
# screening-pilot subdirectory; SCREENING_PILOT_DIR overrides.
PILOT_DIR = os.environ.get("SCREENING_PILOT_DIR", HERE)
if not os.path.exists(os.path.join(PILOT_DIR, "pilot.py")):
    PILOT_DIR = os.path.join(os.path.dirname(HERE),
                             "screening-pilot-2026-12-24")
sys.path.insert(0, PILOT_DIR)
from pilot import observables, sprinkling, layered, kr_bipartite, random_dag, d_mm, parse_snapshots  # noqa

# ---------- spectral dimension ----------
def link_adjacency(A):
    """Undirected adjacency of the link (cover) graph."""
    M = A.astype(np.int32) @ A.astype(np.int32)
    L = A & (M == 0)
    return (L | L.T).astype(float)

def relation_adjacency(A):
    return (A | A.T).astype(float)

def return_probs(adj, tmax=200):
    """Exact average return probability of lazy random walk via spectrum.
    P(t) = (1/N) sum_i ((1+lambda_i)/2)^t, lambda_i eigenvalues of
    symmetric normalized adjacency. Isolated nodes contribute 1 (stay)."""
    N = adj.shape[0]
    deg = adj.sum(axis=1)
    iso = deg == 0
    dinv = np.where(iso, 0.0, 1.0 / np.sqrt(np.maximum(deg, 1e-12)))
    S = adj * dinv[:, None] * dinv[None, :]
    lam = np.linalg.eigvalsh(S)
    mu = np.clip((1.0 + lam) / 2.0, 0.0, 1.0)
    t = np.arange(0, tmax + 1)
    # P(t); isolated nodes: eigenvalue 0 -> mu=0.5 in formula, but true walk
    # stays put with prob 1; correct by replacing their contribution.
    P = (mu[None, :] ** t[:, None]).mean(axis=1)
    n_iso = int(iso.sum())
    if n_iso:
        P = P + (n_iso / N) * (1.0 - 0.5 ** t)
    return t, P

def spectral_dim_curve(A, kind="link", tmax=200):
    adj = link_adjacency(A) if kind == "link" else relation_adjacency(A)
    t, P = return_probs(adj, tmax)
    ds = np.full(len(t), np.nan)
    # central difference in log-log, t>=2
    for i in range(2, len(t) - 1):
        if P[i - 1] > 0 and P[i + 1] > 0:
            ds[i] = -2.0 * (math.log(P[i + 1]) - math.log(P[i - 1])) / \
                    (math.log(t[i + 1]) - math.log(t[i - 1]))
    return t, P, ds

def spectral_dim(A, kind="link", tlo=4, thi=40):
    """Plateau estimate: median of d_s(t) over t in [tlo, thi]."""
    t, P, ds = spectral_dim_curve(A, kind, tmax=max(thi + 2, 60))
    sel = ds[(t >= tlo) & (t <= thi)]
    sel = sel[np.isfinite(sel)]
    return float(np.median(sel)) if len(sel) else float("nan")

# ---------- midpoint scaling ----------
def midpoint_dim(A, mmin_frac=0.25):
    """Midpoint scaling dimension: for the largest interval [i,j] (by interior
    size m), find element k in interior maximizing min(|I(i,k)|,|I(k,j)|);
    ratio r = that max / m relates to dimension via sprinkling calibration
    of the same statistic. Here return raw ratio and m; dimension obtained
    by inverting calibration curve r(d) measured on sprinklings."""
    N = A.shape[0]
    M = (A.astype(np.int32) @ A.astype(np.int32))
    interior = np.where(A, M, -1)
    i, j = np.unravel_index(np.argmax(interior), interior.shape)
    m = int(M[i, j])
    if m < 8:
        return float("nan"), m
    inside = np.where(A[i] & A[:, j])[0]
    best = 0
    for k in inside:
        a = int((A[i] & A[:, k]).sum())
        b = int((A[k] & A[:, j]).sum())
        best = max(best, min(a, b))
    return best / m, m

# ---------- height scaling ----------
def height_dim_single(A):
    """Single-N height is not a dimension; handled at ensemble level via
    height ~ N^(1/d). Placeholder returns height."""
    return observables(A)["height"]

def all_estimators(A):
    o = observables(A)
    o["d_s_link"] = spectral_dim(A, "link")
    o["d_s_rel"] = spectral_dim(A, "relation")
    r, m = midpoint_dim(A)
    o["mid_ratio"] = r
    o["mid_m"] = m
    return o

def spectral_features(A):
    """Features of d_s(t) curve on link graph (naive plateau fails calibration;
    peak/decay features may still discriminate)."""
    t, P, ds = spectral_dim_curve(A, "link", tmax=80)
    seg = ds[2:41]
    i = int(np.nanargmax(seg)) + 2
    return dict(ds_peak=float(ds[i]), ds_tpeak=float(t[i]),
                ds_t4=float(ds[4]), ds_t8=float(ds[8]),
                ds_plateau=spectral_dim(A, "link"),
                mean_deg=float(link_adjacency(A).sum() / A.shape[0]))
