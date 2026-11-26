"""Theorem D(ii): the lower semicontinuous envelope of the Wick-ordered clock form vanishes at
every finite-particle vector.  Illustration for the one-particle vector psi = e_1:
    chi = e_1 + tau t Y e_1,   Y = (1/sqrt2) sum_{k,l in H} y_kl a_k^dag a_l^dag,   H = {2,...,K},
    y_kl = c/(sqrt(kl)(k+l)),  c = 1/sum_H (k+l)^-2,  t = -1/(sqrt2 beta0).
q[chi] is evaluated exactly (one- and three-particle components) and compared with q[e_1]."""
import json, math, sys, numpy as np
from modes import alpha, gauss, blocks
eps = 0.1; out = {}
for s_p in [1.0, 4.0]:
    al = alpha(eps); beta0 = -1j * al / (4 * s_p * eps); t = -1 / (math.sqrt(2) * beta0)
    vs, wv = gauss(eps, 1.0, 96); rows = []
    for K in [8, 32, 128] + ([512] if "--full" in sys.argv else []):
        n = np.arange(2, K + 1); P = n[:, None] + n[None, :]
        c = 1.0 / (1.0 / P**2).sum(); y = c / (np.sqrt(np.outer(n, n)) * P); ny2 = float((y**2).sum())
        A = np.zeros((K, K), complex); B = np.zeros((K, K), complex); prev = eps
        P0 = P1 = P2 = 0.0; dist = 0.0
        for v, wt in zip(vs, wv):
            dA, dB = blocks(K, eps, prev, v, s_p, nq=int(40 * K * (v - prev) / (1 - eps)) + 32); A += dA; B += dB; prev = v
            S = np.eye(K) + A; SH = S[1:, 1:]; col = S[1:, 0]; row = S[0, 1:]
            betaY = (B[1:, 1:] * y).sum(); By1 = B[0, 1:] @ y
            w1 = np.zeros(K, complex); w1[0] = t * math.sqrt(2) * betaY; w1[1:] = 2 * math.sqrt(2) * t * By1
            three = abs(t)**2 * (np.real(S[0, 0]) * np.real((y * (SH @ y @ SH.T)).sum()) + 2 * np.real(col @ y @ (SH @ (y @ row))))
            P0 += wt * np.real(S[0, 0]); P1 += wt * (S[0, :] @ w1); P2 += wt * (np.real(w1.conj() @ S @ w1) + three)
            dist += wt * abs(betaY - beta0)**2
        q = lambda tau: (P0 + 2 * tau * np.real(P1) + tau**2 * P2) / (1 + tau**2 * abs(t)**2 * ny2)
        taus = np.linspace(0, 3, 3001); qq = np.array([q(x) for x in taus]); i = int(qq.argmin())
        rows.append(dict(K=K, c=c, q_e1=P0, q_tau1=float(q(1.0)), q_min=float(qq[i]), tau_min=float(taus[i]), admixture=float(taus[i] * abs(t) * math.sqrt(ny2)),
                         beta_dist=math.sqrt(dist) / (abs(beta0) * math.sqrt(1 - eps))))
        print(f"s_p={s_p} K={K:4d}: c={c:.4f}  q[e_1]={P0:9.3f}  q[chi]/||chi||^2 at tau=1: {q(1.0):9.3f};  minimum over tau: {qq[i]:9.3f} at tau={taus[i]:.2f} "
              f"(admixture norm {taus[i]*abs(t)*math.sqrt(ny2):.4f});  ||beta_Y-beta0||/||beta0|| = {math.sqrt(dist)/(abs(beta0)*math.sqrt(1-eps)):.3f}", flush=True)
    out[str(s_p)] = rows
json.dump(out, open("logs/singular.json", "w"), indent=1)
