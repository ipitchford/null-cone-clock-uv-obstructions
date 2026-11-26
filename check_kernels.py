"""Section 3 / Appendix A checks: kernel asymptotics with explicit constants, the Weyl constant,
the operator bound A(v) <= C_A D, the exact commutator, and the pair-creation limit."""
import json, math, numpy as np
from modes import alpha, f_modes, gauss, blocks, B_asymptotic, C_A, b_star, weyl_lead
eps, s_p = 0.1, 1.0
out = {}
# (1) exact commutator [x(w),x(w')] = (i pi/s_p) sgn(w-w')
n = np.arange(1, 200001); al = alpha(eps); w1, w2 = 0.62, 0.31
c = np.sum((2 / n) * np.imag((np.exp(1j*al*n*(w1-eps)) - 1) * (np.exp(-1j*al*n*(w2-eps)) - 1)))
out["commutator_over_i"] = c; print(f"(1) commutator/i = {c:.6f}   pi = {math.pi:.6f}")
# (2) Lemmas 3.1 and 3.2:  s_p sqrt(nm) |B_nm - leading| <= 17/(8 a^2);  s_p n |A_nn - leading|/2 <= 3/(2 a^2)
rows = []
for (a, b) in [(eps, 1.0), (eps, 0.55), (0.4, 0.7)]:
    K = 96; A, B = blocks(K, eps, a, b, s_p, nq=4800)
    nn = np.arange(1, K + 1); N, Mm = np.meshgrid(nn, nn, indexing="ij")
    lead = np.vectorize(lambda p, q: B_asymptotic(p, q, eps, a, b, s_p))(N, Mm)
    errB = np.max(np.abs(B - lead) * s_p * np.sqrt(N * Mm))
    leadA = al**2 * nn * math.log(b / a) / (2 * s_p)
    errA = np.max(np.abs(np.real(np.diag(A)) - leadA) * s_p * nn / 2)
    rows.append(dict(a=a, b=b, errB=errB, boundB=17/(8*a*a), errA=errA, boundA=3/(2*a*a),
                     maxB=float(np.abs(B).max()), b_star=b_star(eps, a)))
    print(f"(2) [{a},{b}]: max remainder of M_nm = {errB:.3f} <= {17/(8*a*a):.2f};  of M_n,-n = {errA:.3f} <= {3/(2*a*a):.2f};"
          f"  max|B| = {np.abs(B).max():.3f} <= b* = {b_star(eps, a):.2f}")
out["kernel_remainders"] = rows
# (3) Weyl constant Z_K = (1/2) Tr A  vs  lead K(K+1)
rows = []
for K in [8, 32, 128, 512]:
    A, _ = blocks(K, eps, eps, 1.0, s_p); Z = 0.5 * np.real(np.trace(A)); L = weyl_lead(eps, eps, 1.0, s_p) * K * (K + 1)
    rows.append((K, Z, L)); print(f"(3) K={K:4d}  Z = {Z:.2f}   leading = {L:.2f}   difference = {Z-L:.3f}")
out["weyl_constant"] = rows
# (4) operator bound: sup spec D^-1/2 A(v) D^-1/2  vs  C_A
rows = []
for K in [32, 128, 512]:
    A, _ = blocks(K, eps, eps, 1.0, s_p); d = 1 / np.sqrt(np.arange(1, K + 1))
    lam = np.linalg.eigvalsh((A * d[:, None]) * d[None, :]).max(); rows.append((K, lam))
    print(f"(4) K={K:4d}  sup A/D = {lam:.2f}   C_A = {C_A(eps, s_p):.1f}")
out["operator_bound"] = dict(rows=rows, C_A=C_A(eps, s_p))
# (5) integrated pair kernel, single integral:  Bbar_nm = (1/(s_p sqrt(nm))) int (1-w) f_n f_m dw
rows = []
for K in [4, 16, 32, 64, 128, 512]:
    w, wq = gauss(eps, 1.0, max(2000, 24 * K)); f = f_modes([K], w, eps)[0]
    val = np.sum(wq * (1 - w) * f * f) / (s_p * K); rows.append((K, val.real, val.imag))
    print(f"(5) K={K:4d}  Bbar_KK = {val.real:+.5f} {val.imag:+.5f} i")
print(f"    limit -i pi/(4 s_p eps) = -{math.pi/(4*eps):.5f} i")
out["pair_kernel_diagonal"] = dict(rows=rows, limit=-math.pi / (4 * eps))
# (6) Hilbert-Schmidt growth of the integrated pair kernel
rows = []; beta0 = al / (4 * s_p * eps)
for K in [16, 64, 256]:
    _, Bb = blocks(K, eps, eps, 1.0, s_p, weight=lambda w: 1 - w)
    nn = np.arange(1, K + 1); S = (np.outer(nn, nn) / (nn[:, None] + nn[None, :])**2).sum()
    hs = float((np.abs(Bb)**2).sum()); lead = (beta0 * (1 - eps))**2 * S
    rows.append((K, hs, lead, S / K**2)); print(f"(6) K={K:4d}  ||Bbar||_HS^2 = {hs:.1f}   leading = {lead:.1f}   sum nm/(n+m)^2 / K^2 = {S/K**2:.4f}")
out["pair_kernel_HS"] = rows
json.dump(out, open("logs/kernels.json", "w"), indent=1, default=float)
