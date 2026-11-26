"""Theorem G: the cap cost summed over tensor harmonics in the Fock representation.
(a) pair coefficient of one radial mode: s n b_1(n)/(2 pi) -> G0 = int (v-2eps)^2/v^4 dv;
(b) single-mode ground value e_j of the normal-ordered Q_j and e_j/t_j^2 -> limit < 0;
(c) sum_{j<=J} 2(2j+1) e_j against J^4;
(d) K radial modes: ground value E0_j(K), ||V_j||_HS^2 and the lower bound of Theorem G(ii);
(e) per-harmonic lower bound constant of Proposition 9.4."""
import json, math, numpy as np
from qcost import q_blocks
from modes import gauss, bogoliubov, alpha
eps, s = 0.1, 1.0
tj2 = lambda j: (j - 1) * (j + 2) / 2.0
out = {}
G0 = (-1 + 2 * eps - 4 * eps**2 / 3) - (-1 / eps + 2 / eps - 4 / (3 * eps))
print(f"(a) G0 = {G0:.5f}")
rows = []
for n in [1, 2, 4, 16, 64, 256]:
    A2, B2 = q_blocks(n, 2, eps, s, nq=max(4000, 64 * n)); A3, B3 = q_blocks(n, 3, eps, s, nq=max(4000, 64 * n))
    b1 = (B3[-1, -1] - B2[-1, -1]) / (tj2(3) - tj2(2)); a1 = np.real(A3[-1, -1] - A2[-1, -1]) / (tj2(3) - tj2(2))
    rows.append((n, complex(b1), a1)); print(f"    n={n:4d}: s n b_1/(2 pi) = {s*n*b1/(2*math.pi):.5f}   s n a_1/(4 pi) = {s*n*a1/(4*math.pi):.5f}   (limits {G0:.5f}, {1/eps-1+G0:.5f})")
out["pair_coefficient"] = dict(G0=G0, rows=[(n, b.real, b.imag, a) for n, b, a in rows])
A2, B2 = q_blocks(1, 2, eps, s); A3, B3 = q_blocks(1, 3, eps, s)
b1 = (B3[0, 0] - B2[0, 0]) / 3.0; a1 = np.real(A3[0, 0] - A2[0, 0]) / 3.0; a0 = np.real(A2[0, 0]) - 2 * a1
lim = 0.5 * (math.sqrt(a1**2 - 4 * abs(b1)**2) - a1)
print(f"(b) radial mode n0 = 1: A_j = {a0:.3f} + {a1:.4f} t_j^2,  |B_j| = {abs(b1):.4f} t_j^2,  limit of e_j/t_j^2 = {lim:.4f}")
e = lambda j: 0.5 * (math.sqrt((a0 + a1 * tj2(j))**2 - 4 * (abs(b1) * tj2(j))**2) - (a0 + a1 * tj2(j)))
rows = [(j, e(j), e(j) / tj2(j)) for j in [2, 10, 50, 100, 500]]
for r in rows: print(f"    j={r[0]:4d}: e_j = {r[1]:12.2f}   e_j/t_j^2 = {r[2]:.4f}")
out["single_mode"] = dict(a0=a0, a1=a1, b1_abs=abs(b1), limit=lim, rows=rows)
rows = []
for J in [10, 100, 1000]:
    tot = sum(2 * (2 * j + 1) * e(j) for j in range(2, J + 1)); rows.append((J, tot, tot / J**4)); print(f"(c) J={J:5d}: sum_j 2(2j+1) e_j = {tot:.4e}   /J^4 = {tot/J**4:.4f}   (limit {lim/2:.4f})")
out["sum_over_j"] = rows
rows = []
for K in [8, 32, 128]:
    A2, B2 = q_blocks(K, 2, eps, s); A3, B3 = q_blocks(K, 3, eps, s)
    B1 = (B3 - B2) / 3.0; hsB1 = float(np.sqrt((np.abs(B1)**2).sum()))
    delta_K = abs(b1)**2 / (2 * (a1 + a0 / 2) * hsB1)
    for j in [2, 5, 10, 20, 50, 100, 200]:
        A, B = q_blocks(K, j, eps, s); om, U, V = bogoliubov(A, B)
        E0 = -float((om * (np.abs(V)**2).sum(0)).sum()); E0b = 0.5 * om.sum() - 0.5 * float(np.real(np.trace(A)))
        v2 = float((np.abs(V)**2).sum()); lhs = math.sqrt(v2 * (1 + v2))
        rows.append(dict(K=K, j=j, E0=E0, E0_check=E0b, E0_over_t2=E0 / tj2(j), V_HS2=v2, lhs=lhs, delta_K=delta_K, weight=2 * (2 * j + 1) * v2))
        print(f"(d) K={K:4d} j={j:4d}: E0_j = {E0:12.2f} (trace formula {E0b:12.2f})  E0_j/t_j^2 = {E0/tj2(j):8.4f}  ||V_j||_HS^2 = {v2:8.4f}  "
              f"||V||sqrt(1+||V||^2) = {lhs:7.4f} >= delta_K = {delta_K:.4f}", flush=True)
out["multi_mode"] = rows
al = alpha(eps); kappa = 8 * math.pi**3 / ((1 - eps) * s); zeta3 = 1.2020569031595942
C_Q = 2 * (1 - eps)**2 * (2 * math.pi * 36 / (s * eps**4))**2 * 2 * zeta3 / kappa
print(f"(e) per-harmonic lower bound  :Q_j: >= -C_Q t_j^4  with  C_Q = {C_Q:.3e}/s  (not sharp; the computed ground values grow like t_j^2)")
out["C_Q"] = C_Q
json.dump(out, open("logs/angular.json", "w"), indent=1, default=float)
