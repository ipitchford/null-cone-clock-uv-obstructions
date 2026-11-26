"""Theorem A.  Admissible test functions for the focusing field are e_psi = sqrt(w) psi' - psi/sqrt(w)
with psi in C_c^infty(eps,1); for them y(e_psi) = (1/2) int psi' x' dw and
    [y(e_psi1), y(e_psi2)] = i gamma,   gamma = (pi/(2 s_p)) int psi1'' psi2' dw     (Lemma 4.1).
For the pair psi2 = Psi((w-w0)/r), psi1 = r psi2' the normalised commutator
gamma_hat = gamma/(||e1|| ||e2||) is computed (i) from the closed formula, (ii) from the mode sum,
and compared with the lower bound pi^2/(2 s_p r (b + r^2/(pi^2 a)))                (Lemma 4.2)."""
import json, math, numpy as np
from modes import f_modes
u = np.linspace(-0.5, 0.5, 40001)[1:-1]; du = u[1] - u[0]
Psi = np.exp(-1.0 / (1 - 4 * u**2))
d = lambda f: np.gradient(f, du)

def gamma_hat(r, eps=0.1, s_p=1.0, w0=0.5, modes=True):
    w = w0 + r * u; dw = r * du
    psi2 = Psi; dpsi2 = d(Psi) / r; ddpsi2 = d(d(Psi)) / r**2
    psi1 = r * dpsi2; dpsi1 = r * ddpsi2; ddpsi1 = d(d(d(Psi))) / r**2
    e1 = np.sqrt(w) * dpsi1 - psi1 / np.sqrt(w); e2 = np.sqrt(w) * dpsi2 - psi2 / np.sqrt(w)
    n1 = math.sqrt(np.sum(e1**2) * dw); n2 = math.sqrt(np.sum(e2**2) * dw)
    gam = math.pi / (2 * s_p) * np.sum(ddpsi1 * dpsi2) * dw / (n1 * n2)
    gm = float("nan"); moment = abs(np.sum(e1 * w**-1.5) * dw) / n1 + abs(np.sum(e2 * w**-1.5) * dw) / n2
    if modes:
        gm = 0.0
        for lo in range(1, int(80 / r) + 1, 100):
            ns = np.arange(lo, min(lo + 100, int(80 / r) + 1)); f = f_modes(ns, w, eps)
            gm += np.sum(2 * np.imag(((f * e1).sum(1) * dw) * np.conj((f * e2).sum(1) * dw)) / (s_p * ns))
        gm /= n1 * n2
    a, b = w0 - r / 2, w0 + r / 2
    lb = math.pi**2 / (2 * s_p * r * (b + r**2 / (math.pi**2 * a)))
    return gam, gm, lb, moment

if __name__ == "__main__":
    rows = []
    for r in [0.4, 0.2, 0.1, 0.05, 0.025]:
        gam, gm, lb, mom = gamma_hat(r)
        rows.append(dict(r=r, gamma_formula=abs(gam), gamma_modes=abs(gm), lower_bound=lb, small_ball_T1=1 / abs(gam), moment=mom))
        print(f"r={r:5.3f}  |gamma_hat|: formula {abs(gam):8.3f}, mode sum {abs(gm):8.3f}, lower bound {lb:8.3f};   mu(Xi_I <= 1) <= {1/abs(gam):.4f};   |int e w^-3/2| = {mom:.1e}")
    json.dump(dict(rows=rows), open("logs/gaussian.json", "w"), indent=1)
