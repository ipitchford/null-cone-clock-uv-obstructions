"""Finite-truncation illustrations (Section 10): (a) one-particle costs of the
focusing operator on [eps,1]; (b) the Wick-ordered clock in a truncated Fock space;
(c) principal angles between low-lying spectral subspaces of the clock excess W
and the cap cost Q in one harmonic (a numerical estimate in a truncation, not an exact
statement about the untruncated operators)."""
import json, math, numpy as np
from scipy.linalg import eigh
from modes import blocks, symplectic_freqs
from fock import wick_clock, quadratic_operator
from qcost import q_blocks
eps = 0.1; out = {"focusing_costs": {}, "wick_clock": {}, "angles": []}
for K in [64, 256, 1024]:
    w = symplectic_freqs(*blocks(K, eps, eps, 1.0)); out["focusing_costs"][K] = w[:5].tolist()
    print(f"(a) K={K:5d}: s_p * cost = {np.round(w[:5], 2)}")
for s_p in [200.0, 800.0]:
    for K, nmax in [(2, 10), (3, 8), (4, 6)]:
        U, vals, vecs = wick_clock(K, nmax, eps, s_p)
        out["wick_clock"][f"{s_p},{K},{nmax}"] = dict(vacuum=float(U[0, 0].real), levels=vals[:5].tolist())
        print(f"(b) s_p={s_p:.0f} K={K} nmax={nmax}: <0|u|0> = {U[0,0].real:.10f};  lowest levels {np.round(vals[:4], 4)}", flush=True)
K, nmax, j = 3, 7, 2
AW, BW = blocks(K, eps, eps, 1.0, weight=lambda w: 1 - w); AQ, BQ = q_blocks(K, j, eps)
eW, VW = eigh(quadratic_operator(AW, BW, K, nmax)); eQ, VQ = eigh(quadratic_operator(AQ, BQ, K, nmax))
for n in [3, 6, 10, 15, 20]:
    sv = np.linalg.svd(VW[:, :n].conj().T @ VQ[:, :n], compute_uv=False)
    out["angles"].append((n, float(sv[0]), int(np.sum(sv > 1 - 1e-9))))
    print(f"(c) lowest {n:2d} levels of each: largest cosine {sv[0]:.6f}; cosines equal to 1 within 1e-9: {int(np.sum(sv > 1 - 1e-9))}")
json.dump(out, open("logs/fock.json", "w"), indent=1)
