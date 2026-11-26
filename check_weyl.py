"""Theorems B and C.  Weyl-ordered ground value E0W = (1/4)||sqrt(M) eta sqrt(M)||_1,
compared with Z = (1/2)Tr A, the Powers-Stormer bound 2 sqrt(b* Z/s_p) K^(3/4) and the
leading term; normal-ordered ground value E0 = E0W - Z compared with the two-sided bound
-2 Tr(B A^-1 conj B) <= E0 <= (Takagi product state) <= -||B||_HS^2/lambda_max(A);
superadditivity defect under subdivision."""
import json, math, numpy as np
from modes import blocks, weyl_ground, b_star, weyl_lead
eps, s_p = 0.1, 1.0
out = {"weyl": [], "normal": [], "subdivision": {}}
for (a, b) in [(eps, 1.0), (0.4, 0.7)]:
    for K in [8, 16, 32, 64, 128, 256, 512]:
        A, B = blocks(K, eps, a, b, s_p)
        EW, mmin = weyl_ground(A, B); Z = 0.5 * float(np.real(np.trace(A)))
        bound = 2 * math.sqrt(b_star(eps, a) * Z / s_p) * K**0.75
        lead = weyl_lead(eps, a, b, s_p) * K * K
        dA = np.real(np.diag(A)); dB = np.abs(np.diag(B))
        prod = float(np.sum(0.5 * (np.sqrt(np.clip(dA**2 - 4 * dB**2, 0, None)) - dA)))
        simple = -float(np.sum(dB**2 / dA))
        # Takagi basis: B conj(u) = sigma u  <=>  [[X,Y],[Y,-X]](p,q) = sigma (p,q), u = p + i q
        X, Y = B.real, B.imag; sg, V = np.linalg.eigh(np.block([[X, Y], [Y, -X]]))
        sg, V = sg[K:], V[:, K:]; U = V[:K] - 1j * V[K:]                      # columns conj(u_i), unit norm
        At = np.real(np.einsum("ni,nm,mi->i", U.conj(), A, U))
        takagi = float(np.sum(0.5 * (np.sqrt(np.clip(At**2 - 4 * sg**2, 0, None)) - At)))
        hs = float((np.abs(B)**2).sum()); lmax = float(np.linalg.eigvalsh(A).max())
        lower = -2 * float(np.real(np.trace(B @ np.linalg.solve(A, B.conj()))))
        out["weyl"].append(dict(a=a, b=b, K=K, E0W=EW, Z=Z, PS_bound=bound, lead=lead, ratio=EW / lead, min_eig_M=mmin))
        out["normal"].append(dict(a=a, b=b, K=K, E0=EW - Z, product_state=prod, simple_bound=simple, takagi_state=takagi,
                                  hs_bound=-hs / lmax, lower_bound=lower))
        print(f"[{a},{b}] K={K:4d}  E0W={EW:13.3f}  Z={Z:13.3f}  Z-E0W={Z-EW:9.3f} <= {bound:10.1f}  E0W/(cK^2)={EW/lead:.4f}  "
              f"| E0={EW-Z:9.3f}  lower bound -2Tr(B A^-1 conj B)={lower:10.2f}  Takagi product state={takagi:9.3f}  -||B||_HS^2/lmax(A)={-hs/lmax:8.3f}  diagonal product state={prod:7.3f}", flush=True)
for c in [0.4, 0.7]:
    rows = []
    for K in [16, 32, 64, 128, 256]:
        E = lambda lo, hi: (lambda A, B: weyl_ground(A, B)[0] - 0.5 * float(np.real(np.trace(A))))(*blocks(K, eps, lo, hi, s_p))
        Ew, E1, E2 = E(eps, 1.0), E(eps, c), E(c, 1.0)
        rows.append((K, Ew, E1 + E2, Ew - E1 - E2))
        print(f"split at {c}: K={K:4d}  E0[eps,1]={Ew:9.3f}  E0[eps,c]+E0[c,1]={E1+E2:9.3f}  defect={Ew-E1-E2:8.3f}  defect/K={(Ew-E1-E2)/K:.3f}", flush=True)
    out["subdivision"][str(c)] = rows
json.dump(out, open("logs/weyl_normal.json", "w"), indent=1)
