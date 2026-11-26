"""Automated checks.  Every quantity is recomputed here; no log file is read.
Run:  python test_all.py"""
import math, numpy as np
from modes import alpha, blocks, B_asymptotic, weyl_ground, b_star, weyl_lead, C_A, gauss, f_modes, bogoliubov
from qcost import q_blocks, w_blocks, freqs
eps, s_p = 0.1, 1.0
def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name, detail)
    if not ok: raise SystemExit(1)
al = alpha(eps)
# 1. commutator
n = np.arange(1, 200001)
c = np.sum((2 / n) * np.imag((np.exp(1j*al*n*0.52) - 1) * (np.exp(-1j*al*n*0.21) - 1)))
check("1  commutator [x,x'] = i pi sgn / s_p", abs(c - math.pi) < 1e-3, f"{c:.5f}")
# 2. kernel remainders (Lemma 3.1)
K = 48; A, B = blocks(K, eps, 0.4, 0.7, s_p, nq=4800); nn = np.arange(1, K + 1)
lead = np.array([[B_asymptotic(p, q, eps, 0.4, 0.7) for q in nn] for p in nn])
err = np.max(np.abs(B - lead) * np.sqrt(np.outer(nn, nn)))
check("2  kernel remainder <= 17/(8 a^2)", err <= 17 / (8 * 0.16), f"{err:.3f} <= {17/(8*0.16):.3f}")
# 3-4. Theorem B
K = 256; A, B = blocks(K, eps, eps, 1.0); Z = 0.5 * np.real(np.trace(A)); EW, mmin = weyl_ground(A, B); lead = weyl_lead(eps, eps, 1.0)
check("3  Weyl constant", abs(Z / (lead * K * (K + 1)) - 1) < 1e-3, f"{Z:.1f}")
check("4  trace-norm bound and ratio", 0 <= Z - EW <= 2 * math.sqrt(b_star(eps, eps) * Z) * K**0.75 and abs(EW / (lead * K * K) - 1) < 0.01, f"Z-E0W={Z-EW:.2f}, ratio={EW/(lead*K*K):.4f}")
# 5. Theorem C and Lemma 3.5
E0 = EW - Z; hs = (np.abs(B)**2).sum(); lmax = np.linalg.eigvalsh(A).max(); low = -2 * np.real(np.trace(B @ np.linalg.solve(A, B.conj())))
check("5  -2Tr(B A^-1 B*) <= E0 <= -||B||^2/lmax(A)", low <= E0 <= -hs / lmax < 0, f"{low:.1f} <= {E0:.1f} <= {-hs/lmax:.1f}")
dh = 1 / np.sqrt(np.arange(1, K + 1)); ev = np.linalg.eigvalsh((A * dh[:, None]) * dh[None, :])
wA, VA = np.linalg.eigh(A); Ais = (VA / np.sqrt(wA)) @ VA.conj().T; gn = np.linalg.norm(Ais.conj() @ (2 * B) @ Ais, 2)
check("5b c_A D <= A <= C_A D and 1 - ||G|| >= eps", 2 * math.pi**2 / (1 - eps) <= ev.min() and ev.max() <= C_A(eps) and 1 - gn >= eps, f"[{ev.min():.2f}, {ev.max():.1f}], 1-||G||={1-gn:.3f}")
om, U, V = bogoliubov(A, B); W = (np.abs(V)**2).sum()
check("5c E0 = -sum omega ||v||^2, omega_min bound, NNS bound", abs(E0 + (om * (np.abs(V)**2).sum(0)).sum()) < 1e-6 * abs(E0) + 1e-6 and om[0] >= 2 * math.pi**2 / (1 - eps)
      and W <= (2 * np.linalg.norm(Ais.conj() @ (2 * B) @ Ais) / (1 - gn))**2, f"||V||_HS^2={W:.4f}")
# 6. Theorem A
from check_gaussian import gamma_hat
gam, gm, lb, mom = gamma_hat(0.1)
check("6  admissible pair: formula = mode sum >= lower bound", abs(gam / gm - 1) < 1e-4 and abs(gam) >= lb > 0 and mom < 1e-8, f"{abs(gam):.2f} >= {lb:.2f}")
# 7. Theorem D(i): null sequence for the vacuum
def seq(K):
    nn = np.arange(1, K + 1); P = nn[:, None] + nn[None, :]; cK = 1 / (1 / P**2).sum(); Psi = cK / (np.sqrt(np.outer(nn, nn)) * P)
    vs, wv = gauss(eps, 1.0, 48); beta0 = -1j * al / (4 * eps); vac = []; tp = 0.0
    for v, wt in zip(vs, wv):
        A, B = blocks(K, eps, eps, v); vac.append((B * Psi).sum()); IA = np.eye(K) + A; tp += wt * np.real((Psi * (IA @ Psi @ IA.T)).sum())
    return cK, math.sqrt((Psi**2).sum()), math.sqrt((wv * abs(np.array(vac) - beta0)**2).sum()) / (abs(beta0) * math.sqrt(1 - eps)), tp
c1, n1, d1, t1 = seq(16); c2, n2, d2, t2 = seq(64)
check("7  Theorem D(i): norm, vacuum-component distance, two-particle part decrease", n2 < n1 and d2 < d1 and t2 < t1 and t2 <= (1 - eps) * (1 + C_A(eps))**2 * c2, f"dist {d1:.3f}->{d2:.3f}")
# 8. pair-kernel limit
w, wq = gauss(eps, 1.0, 12000); f = f_modes([512], w, eps)[0]; val = np.sum(wq * (1 - w) * f * f) / 512
check("8  Bbar_nn -> -i pi/(4 eps)", abs(val.imag + math.pi / (4 * eps)) < 1e-3, f"{val.imag:.5f}")
# 9. Wick-ordered clock vacuum reading
from fock import wick_clock
Uc, _, _ = wick_clock(3, 6, eps, 200.0)
check("9  Wick vacuum reading", abs(Uc[0, 0].real - (1 - eps)) < 1e-10, f"{Uc[0,0].real:.12f}")
# 10. cap cost with the tensor-harmonic normalisation
wj, d = freqs(*q_blocks(64, 2, eps), return_diagnostics=True)
check("10 cost spectrum j=2 and solver diagnostics", abs(wj[0] - 348.52) < 0.05 and d["min_eig_M"] > 0 and d["pairing_defect"] < 1e-6, f"{wj[0]:.3f}")
# 11. counting constant (fit regenerated)
from check_counting import run
out = run(K=64, J=140, verbose=False)
check("11 fitted counting constant vs (1-eps^3)/(1152 pi^7)", abs(out["C_fit"] / out["C_analytic"] - 1) < 0.02 and abs(out["coefficient_analytic"] - 0.064842) < 1e-5, f"{out['C_fit']:.4e} vs {out['C_analytic']:.4e}")
# 12. combined-constraint coefficient (Theorem E applied to H)
vv, wq = gauss(eps, 1.0, 4000)
def cH(delta, Qs):
    a = 4 * math.pi**2 / Qs + math.pi * (1 - vv) / (vv * (1 - eps) * delta); b = 4 * math.pi**2 / (Qs * vv**2)
    return (4 / 3) * (18 * (math.pi**4 / 90) * np.sum(wq / (a**2 * b)) / (6 * math.pi))**0.25
check("12 combined coefficients", abs(cH(0.05, 1.0) - 0.0541) < 5e-4 and abs(cH(0.2, 2.0) - 0.0970) < 5e-4 and abs(cH(1e9, 1.0) - 0.064842) < 5e-5, f"{cH(0.05,1.0):.4f}, {cH(0.2,2.0):.4f}")
# 13. Theorem G
G0 = (-1 + 2 * eps - 4 * eps**2 / 3) - (-1 / eps + 2 / eps - 4 / (3 * eps)); tj2 = lambda j: (j - 1) * (j + 2) / 2
A2, B2 = q_blocks(256, 2, eps, nq=16384); A3, B3 = q_blocks(256, 3, eps, nq=16384); b1 = (B3[-1, -1] - B2[-1, -1]) / 3
A2, B2 = q_blocks(8, 2, eps); A3, B3 = q_blocks(8, 3, eps); B1 = (B3 - B2) / 3; a1 = np.real(A3[0, 0] - A2[0, 0]) / 3; a0 = np.real(A2[0, 0]) - 2 * a1
A, B = q_blocks(8, 200, eps); om, U, V = bogoliubov(A, B); v2 = (np.abs(V)**2).sum(); E0j = -(om * (np.abs(V)**2).sum(0)).sum()
ej = 0.5 * (math.sqrt((a0 + a1 * tj2(200))**2 - 4 * (abs(B1[0, 0]) * tj2(200))**2) - (a0 + a1 * tj2(200)))
check("13 Theorem G: pair coefficient -> G0; E0_j <= e_j < 0; ||V|| bound", abs(256 * b1.real / (2 * math.pi) / G0 - 1) < 0.01 and E0j <= ej < -tj2(200)
      and math.sqrt(v2 * (1 + v2)) >= abs(E0j) / (2 * np.linalg.norm(B)), f"e_j/t_j^2={ej/tj2(200):.3f}, ||V_j||_HS^2={v2:.3f}")
# 14. Proposition 6.2 criterion
def crit(K, sp):
    A, B = blocks(K, eps, eps, 1.0, sp); om, U, V = bogoliubov(A, B); E = np.exp(om / 2)
    return np.linalg.norm((E[:, None] * np.linalg.solve(U, V.conj())) * E[None, :], 2)
check("14 exponential-domain criterion first met at K = 5 for s_p = 100", crit(4, 100.0) < 1 <= crit(5, 100.0), f"{crit(4,100.0):.3f}, {crit(5,100.0):.3f}")
# 15. Theorem D(ii): one-particle vector
def one_particle(K):
    beta0 = -1j * al / (4 * eps); t = -1 / (math.sqrt(2) * beta0); n = np.arange(2, K + 1); P = n[:, None] + n[None, :]
    cc = 1 / (1 / P**2).sum(); y = cc / (np.sqrt(np.outer(n, n)) * P); vs, wv = gauss(eps, 1.0, 48); q = 0.0
    for v, wt in zip(vs, wv):
        A, B = blocks(K, eps, eps, v); S = np.eye(K) + A; SH = S[1:, 1:]; w1 = np.zeros(K, complex)
        w1[0] = 1 + t * math.sqrt(2) * (B[1:, 1:] * y).sum(); w1[1:] = 2 * math.sqrt(2) * t * (B[0, 1:] @ y)
        q += wt * (np.real(w1.conj() @ S @ w1) + abs(t)**2 * (np.real(S[0, 0]) * np.real((y * (SH @ y @ SH.T)).sum()) + 2 * np.real(S[1:, 0] @ y @ (SH @ (y @ S[0, 1:])))))
    return cc, q
(ca, qa), (cb, qb) = one_particle(16), one_particle(64)
check("15 Theorem D(ii): q[e_1 + t Y e_1] decreases in proportion to c", qb < qa and abs((qb / cb) / (qa / ca) - 1) < 0.35, f"q/c = {qa/ca:.0f}, {qb/cb:.0f}")
# 16. soft modes and concentration
f1 = [freqs(*w_blocks(Kc, eps))[0] for Kc in (64, 256)]
A, B = blocks(256, eps, eps, 1.0); var = 0.25 * (np.abs(A)**2).sum() + (np.abs(B)**2).sum(); Z = 0.5 * np.real(np.trace(A))
check("16 clock-excess cost decreases with K; Chebyshev ratio 4Var/Z^2 < 10/K", f1[1] < f1[0] and 4 * var / Z**2 < 10 / 256, f"{f1[0]:.3f} -> {f1[1]:.3f}; {4*var/Z**2:.4f}")
print("all tests passed")
