"""Theorem D.  Psi_K = c_K sum_{n,m<=K} e_n (x) e_m / (sqrt(nm)(n+m)),  c_K = 1/sum (n+m)^-2.
Reports: ||Psi_K|| -> 0;  the vacuum component beta_K(v) = sum B_nm(v) Psi_nm -> beta0 in L2(eps,1);
the two-particle part int <Psi,(1+A(v))^{x2} Psi> dv <= (1-eps) C^2 c_K -> 0;  q[Psi_K];
and the lowest clock expectation reached on the line Omega + t Psi_K (Corollary 7.3)."""
import json, math, sys, numpy as np
from modes import alpha, gauss, blocks, C_A
eps = 0.1
out = {}
for s_p in [1.0, 4.0, 100.0]:
    al = alpha(eps); beta0 = -1j * al / (4 * s_p * eps); limit = 2 * abs(beta0)**2 * (1 - eps)
    print(f"s_p={s_p}: beta0 = {beta0:.4f};  lim q[Psi_K] = pi^2/(2 s_p^2 eps^2 (1-eps)) = {limit:.3f};  C = 1 + C_A = {1 + C_A(eps, s_p):.1f}")
    vs, wv = gauss(eps, 1.0, 96); rows = []
    for K in ([8, 32, 128, 512] + ([2048] if "--full" in sys.argv else []) if s_p == 1.0 else [8, 128] + ([2048] if "--full" in sys.argv else [])):
        n = np.arange(1, K + 1); P = n[:, None] + n[None, :]
        cK = 1.0 / (1.0 / P**2).sum(); Psi = cK / (np.sqrt(np.outer(n, n)) * P)
        norm = math.sqrt((Psi**2).sum()); DD = float((np.outer(n, n) * Psi**2).sum())
        A = np.zeros((K, K), complex); B = np.zeros((K, K), complex); prev = eps
        vac = []; tp = 0.0; sup = 0.0
        for v, wt in zip(vs, wv):
            dA, dB = blocks(K, eps, prev, v, s_p, nq=int(40 * K * (v - prev) / (1 - eps)) + 32)
            A += dA; B += dB; prev = v
            vac.append((B * Psi).sum()); IA = np.eye(K) + A
            tp += wt * float(np.real((Psi * (IA @ Psi @ IA.T)).sum()))
        d = 1 / np.sqrt(n); sup = float(np.linalg.eigvalsh(((np.eye(K) + A) * d[:, None]) * d[None, :]).max())
        vac = np.array(vac)
        dist = math.sqrt((wv * abs(vac - beta0)**2).sum()) / (abs(beta0) * math.sqrt(1 - eps))
        vacpart = 2 * float((wv * abs(vac)**2).sum()); q = vacpart + tp
        cross = math.sqrt(2) * abs((wv * vac).sum())           # |q(Omega, Psi_K)|
        qmin = (1 - eps) - cross**2 / q; tnorm = cross / q * norm
        rows.append(dict(K=K, cK=cK, norm=norm, DD=DD, vac_dist=dist, vac_part=vacpart, two_particle=tp, q=q,
                         sup_ratio=sup, clock_min=qmin, admixture_norm=tnorm))
        print(f"  K={K:5d}  c_K={cK:.4f}  ||Psi||={norm:.4f}  ||beta_K-beta0||/||beta0||={dist:.4f}  vacuum part={vacpart:8.2f}  "
              f"two-particle={tp:8.2f}  q={q:8.2f}  sup(1+A)/D={sup:7.2f}  | min clock on Omega+t Psi = {qmin:.4f} (admixture norm {tnorm:.5f})", flush=True)
    out[str(s_p)] = dict(beta0_abs=abs(beta0), limit=limit, C=1 + C_A(eps, s_p), rows=rows)
json.dump(out, open("logs/closability.json", "w"), indent=1)
