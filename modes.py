"""Mode functions and exact kernels of the linearised null-cone model.

x(w) = sum_{n != 0} c_n (exp(i alpha n (w - eps)) - 1),  alpha = 2 pi/(1 - eps),
[c_n, c_n^dag] = 1/(s_p n),  y = (x' - x/w)/(2 sqrt w),  Xi_[a,b] = int_a^b y^2 dw.
f_n(w) is the mode function of y:  y = sum_n c_n f_n,  f_{-n} = conj(f_n).
"""
import math
import numpy as np
from numpy.polynomial.legendre import leggauss


def alpha(eps):
    return 2 * math.pi / (1 - eps)


def f_modes(ns, w, eps):
    """f_n(w) for an array of mode numbers ns (rows) on points w (columns)."""
    ns = np.asarray(ns)[:, None]
    ph = np.exp(1j * alpha(eps) * ns * (w - eps))
    return (1j * alpha(eps) * ns * ph - (ph - 1) / w) / (2 * np.sqrt(w))


_X16, _W16 = leggauss(16)


def gauss(a, b, n):
    """Composite 16-point Gauss-Legendre rule on [a, b] with about n nodes.
    (A single high-order rule costs O(n^3) to construct; panels cost O(n).)"""
    P = max(1, int(math.ceil(n / 16)))
    edges = np.linspace(a, b, P + 1)
    h = (edges[1:] - edges[:-1]) / 2
    mid = (edges[1:] + edges[:-1]) / 2
    x = (mid[:, None] + h[:, None] * _X16[None, :]).ravel()
    w = (h[:, None] * _W16[None, :]).ravel()
    return x, w


def blocks(K, eps, a, b, s_p=1.0, weight=None, nq=None):
    """A (number-conserving, Hermitian PSD) and B (pair, symmetric) kernels of
    Xi_[a,b] in the first K modes; optional extra weight(w) under the integral."""
    nq = nq or max(640, 24 * K)
    w, wq = gauss(a, b, nq)
    f = f_modes(np.arange(1, K + 1), w, eps)
    if weight is not None:
        wq = wq * weight(w)
    lam = 1 / np.sqrt(s_p * np.arange(1, K + 1))
    L = np.outer(lam, lam)
    Mpm = (f * wq) @ f.conj().T          # int f_n conj(f_m)
    Mpp = (f * wq) @ f.T                 # int f_n f_m
    return 2.0 * (Mpm * L).T, Mpp * L


def B_asymptotic(n, m, eps, a, b, s_p=1.0):
    """Leading term of B_nm[a,b] (Lemma 3.1): error <= 17/(8 a^2 s_p sqrt(nm))."""
    al = alpha(eps); N = n + m
    return 1j * al / (4 * s_p) * math.sqrt(n * m) / N * (
        np.exp(1j * al * N * (b - eps)) / b - np.exp(1j * al * N * (a - eps)) / a)


def hmatrix(A, B):
    """Classical Hamiltonian matrix M = [[A, 2 conj(B)],[2B, conj(A)]]."""
    return np.block([[A, 2 * B.conj()], [2 * B, A.conj()]])


def psd_sqrt(M):
    w, V = np.linalg.eigh((M + M.conj().T) / 2)
    return (V * np.sqrt(np.clip(w, 0, None))) @ V.conj().T


def weyl_ground(A, B):
    """inf spec of the Weyl-ordered quadratic operator = (1/4) || sqrt(M) eta sqrt(M) ||_1.
    Returns (value, max |imag part| diagnostic = 0 by construction, min eig of M)."""
    K = A.shape[0]
    M = hmatrix(A, B)
    R = psd_sqrt(M)
    eta = np.diag(np.r_[np.ones(K), -np.ones(K)])
    S = R @ eta @ R
    ev = np.linalg.eigvalsh((S + S.conj().T) / 2)
    return 0.25 * np.sum(np.abs(ev)), float(np.min(np.linalg.eigvalsh((M + M.conj().T) / 2)))


def symplectic_freqs(A, B):
    """One-particle frequencies via the Hermitian form sqrt(M) eta sqrt(M) (no
    non-Hermitian eigenproblem; eigenvalues are real by construction)."""
    K = A.shape[0]
    R = psd_sqrt(hmatrix(A, B))
    eta = np.diag(np.r_[np.ones(K), -np.ones(K)])
    S = R @ eta @ R
    ev = np.linalg.eigvalsh((S + S.conj().T) / 2)
    return np.sort(ev[ev > 0])[:K] if (ev > 0).sum() >= K else np.sort(np.abs(ev))[K:]


def normal_ordered_ground(A, B):
    """Lowest eigenvalue of the normal-ordered form a^dag A a + (B a a + h.c.):
    E0 = E0_Weyl - (1/2) Tr A."""
    return weyl_ground(A, B)[0] - 0.5 * float(np.real(np.trace(A)))


def C_A(eps, s_p=1.0):
    """Constant of Lemma 3.3:  A(v) <= C_A D for every v in [eps, 1]."""
    al = alpha(eps)
    return (al**2 * (1 - eps) + (2 / eps**2) * (1 - eps) * (1 + math.pi**2 / 6)) / (eps * s_p)


def b_star(eps, a):
    """Constant of Lemma 3.1:  |B_nm[a,b]| <= b_star / s_p."""
    return alpha(eps) / (4 * a) + 17 / (8 * a**2)


def weyl_lead(eps, a, b, s_p=1.0):
    """Leading coefficient of Theorem B: pi^2 ln(b/a) / (2 s_p (1-eps)^2)."""
    return math.pi**2 * math.log(b / a) / (2 * s_p * (1 - eps)**2)


def bogoliubov(A, B):
    """Williamson normal form of M = [[A, 2 conj(B)],[2B, conj(A)]] > 0:
    returns (omega, U, V) with  a = U b + conj(V) b^dag,  U^dag U - V^dag V = 1,
    and  a^dag A a + (B a a + h.c.)  =  sum_i omega_i b_i^dag b_i + E0,
    E0 = - sum_i omega_i ||v_i||^2  (v_i = i-th column of V)."""
    K = A.shape[0]
    M = hmatrix(A, B); M = (M + M.conj().T) / 2
    R = psd_sqrt(M)
    eta = np.r_[np.ones(K), -np.ones(K)]
    S = (R * eta) @ R
    ev, W = np.linalg.eigh((S + S.conj().T) / 2)
    om, W = ev[K:], W[:, K:]
    Z = np.linalg.solve(R, W) * np.sqrt(om)[None, :]
    return om, Z[:K], Z[K:]
