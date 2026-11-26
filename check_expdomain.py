"""Section 6: what normal ordering does at finite resolution.
(a) uniform bounds of Lemma 3.5:  A >= c_A D,  1 - ||G|| >= eps,  omega_min >= c_A = 2 pi^2/((1-eps) s_p);
(b) ||V_K||_HS^2 against the bound (C_V (1 + ln K))^2 from Nam-Napiorkowski-Solovej;
(c) Proposition 6.2: the vacuum leaves the form domain of exp(:Xi_K:) when
    || e^{omega/2} U^{-1} conj(V) e^{omega/2} || >= 1; smallest such K for several s_p;
(d) Proposition 5.3: Chebyshev bound 4 Var/Z^2 for the classical Xi_K under the vacuum Wigner measure;
(e) || :Xi_K: Omega || = sqrt(2) ||B_K||_HS  (Proposition 6.1)."""
import json, math, numpy as np
from modes import blocks, bogoliubov, b_star, alpha
eps = 0.1; out = {}
cA = lambda s_p: 2 * math.pi**2 / ((1 - eps) * s_p)
rows = []
for K in [8, 32, 128, 512]:
    A, B = blocks(K, eps, eps, 1.0, 1.0); n = np.arange(1, K + 1); dh = 1 / np.sqrt(n)
    lamA = np.linalg.eigvalsh((A * dh[:, None]) * dh[None, :]).min()
    wA, VA = np.linalg.eigh(A); Ais = (VA / np.sqrt(wA)) @ VA.conj().T
    G = Ais.conj() @ (2 * B) @ Ais; gn = np.linalg.norm(G, 2); ghs = np.linalg.norm(G)
    om, U, V = bogoliubov(A, B); v2 = float((np.abs(V)**2).sum())
    CV = 2 * b_star(eps, eps) * (1 - eps) / (eps * math.pi**2)
    rows.append(dict(K=K, A_over_D_min=lamA, cA=cA(1.0), one_minus_G=1 - gn, G_HS=ghs, om_min=om[0], om_bound=cA(1.0), V_HS2=v2, NNS=(2 * ghs / (1 - gn))**2, crude=(CV * (1 + math.log(K)))**2))
    print(f"(a,b) K={K:4d}: min A/D = {lamA:7.3f} >= c_A = {cA(1.0):.3f};  1-||G|| = {1-gn:.4f} >= {eps};  omega_min = {om[0]:.3f} >= {cA(1.0):.3f};  "
          f"||V||_HS^2 = {v2:.4f} <= (2||G||_HS/(1-||G||))^2 = {(2*ghs/(1-gn))**2:.2f}", flush=True)
out["uniform"] = rows
rows = []
for s_p in [10.0, 20.0, 50.0, 100.0, 200.0]:
    K0 = None; trace = []
    for K in range(1, 97):
        A, B = blocks(K, eps, eps, 1.0, s_p); om, U, V = bogoliubov(A, B)
        if om.max() > 600: break
        Kmat = np.linalg.solve(U, V.conj()); E = np.exp(om / 2)
        nrm = np.linalg.norm((E[:, None] * Kmat) * E[None, :], 2); trace.append((K, float(nrm)))
        if nrm >= 1: K0 = K; break
    rows.append(dict(s_p=s_p, K0=K0, last=trace[-1], heuristic=s_p * math.log(max(s_p, 3)) / 56))
    print(f"(c) s_p={s_p:6.1f}: criterion first met at K0 = {K0}  (norm {trace[-1][1]:.3g} at K={trace[-1][0]}; one below: {trace[-2][1] if len(trace)>1 else float('nan'):.3g})", flush=True)
out["exp_domain"] = rows
rows = []
for K in [16, 64, 256, 1024]:
    A, B = blocks(K, eps, eps, 1.0, 1.0); Z = 0.5 * float(np.real(np.trace(A)))
    var = 0.25 * float((np.abs(A)**2).sum()) + float((np.abs(B)**2).sum()); hsB = math.sqrt(float((np.abs(B)**2).sum()))
    rows.append(dict(K=K, Z=Z, var=var, cheb=4 * var / Z**2, K_cheb=4 * var / Z**2 * K, normXiOmega=math.sqrt(2) * hsB))
    print(f"(d,e) K={K:5d}: Z = {Z:12.1f}  Var = {var:12.4g}  4Var/Z^2 = {4*var/Z**2:.5f}  (x K = {4*var/Z**2*K:.3f});   ||:Xi_K: Omega|| = {math.sqrt(2)*hsB:10.2f}  (/K = {math.sqrt(2)*hsB/K:.3f})", flush=True)
out["concentration"] = rows
json.dump(out, open("logs/expdomain.json", "w"), indent=1, default=float)
