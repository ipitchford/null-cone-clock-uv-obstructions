"""Cost functional of the source's eq. (D.40) for one tensor harmonic of degree j,

    Q_j[h] = int_eps^1 ( |varpi|^2 + v^2 |h'|^2 / 8 ) dv,
    v^2 varpi(v) = -(t_j/2) int_eps^v w^2 h'(w) dw,   t_j^2 = (j-1)(j+2)/2,

with h = x/v and x = sum_n c_n (exp(i theta_n) - 1).  The coefficients h_I of the source refer
to tensor harmonics with unit tensor norm, int Y_AB Y^AB dOmega = 1 (this is the normalisation
for which the divergence coefficient is t_j, Section 9.1 of the paper).  In the polarisation
coordinates z their norm is 1/2, so the symplectic coefficient is hbar s/(32 pi^2) and
[c_n, c_n^dag] = 8 pi/(s n).  The identity int_eps^v w^2 h' dw = v x(v) - 2 int_eps^v x dw
is used in closed form.  Frequencies are returned in units of 1/s."""
import math
import numpy as np
from modes import alpha, gauss, hmatrix, psd_sqrt


def q_blocks(K, j, eps=0.1, s=1.0, nq=None):
    v, wq = gauss(eps, 1.0, nq or max(640, 24 * K))
    al = alpha(eps)
    n = np.arange(1, K + 1)[:, None]
    ph = np.exp(1j * al * n * (v - eps))
    dx = 1j * al * n * ph
    dh = dx / v - (ph - 1) / v**2
    cum = v * (ph - 1) - 2 * ((ph - 1) / (1j * al * n) - (v - eps))
    tj = math.sqrt((j - 1) * (j + 2) / 2.0)
    F1 = (-(tj / 2) * cum / v**2) * np.sqrt(wq)
    F2 = (v * dh / math.sqrt(8)) * np.sqrt(wq)
    lam = np.sqrt(8 * math.pi / (s * np.arange(1, K + 1)))
    L = np.outer(lam, lam)
    return 2.0 * ((F1 @ F1.conj().T + F2 @ F2.conj().T) * L).T, (F1 @ F1.T + F2 @ F2.T) * L


def w_blocks(K, eps=0.1, s=1.0, nq=None):
    """Linearised clock excess for one harmonic I:  W_I = (1/8pi) int_eps^1 (1-w) y_I^2 dw with
    [c_n, c_n^dag] = 8 pi/(s n); the product (1/8pi)(8pi/(s n)) = 1/(s n) is convention independent."""
    w, wq = gauss(eps, 1.0, nq or max(640, 24 * K))
    al = alpha(eps)
    n = np.arange(1, K + 1)[:, None]
    ph = np.exp(1j * al * n * (w - eps))
    f = (1j * al * n * ph - (ph - 1) / w) / (2 * np.sqrt(w)) * np.sqrt((1 - w) * wq)
    lam = np.sqrt(1.0 / (s * np.arange(1, K + 1)))      # (1/8pi) * 8pi/(s n)
    L = np.outer(lam, lam)
    return 2.0 * ((f @ f.conj().T) * L).T, (f @ f.T) * L


def freqs(A, B, return_diagnostics=False):
    """One-particle frequencies = positive eigenvalues of the Hermitian matrix
    sqrt(M) eta sqrt(M), M = [[A, 2 conj(B)],[2B, conj(A)]].  No non-Hermitian
    eigenproblem is solved, so no imaginary parts are discarded.  Diagnostics:
    smallest eigenvalue of M (must be >= 0) and the pairing defect
    max_i |omega_i^+ + omega_i^-| (must vanish)."""
    K = A.shape[0]
    M = hmatrix(A, B); M = (M + M.conj().T) / 2
    mmin = float(np.linalg.eigvalsh(M).min())
    R = psd_sqrt(M)
    eta = np.r_[np.ones(K), -np.ones(K)]
    S = (R * eta) @ R
    ev = np.linalg.eigvalsh((S + S.conj().T) / 2)
    pos, neg = ev[K:], -ev[:K][::-1]
    if return_diagnostics:
        return pos, dict(min_eig_M=mmin, pairing_defect=float(np.max(np.abs(pos - neg))))
    return pos
