"""Truncated Fock space for K modes with at most nmax quanta in total, and the
Wick-ordered exponential  :exp(Xi): = exp(X) Gamma(1+A) exp(X^dag)  on it."""
import itertools, math
from functools import lru_cache
import numpy as np
from scipy.linalg import expm, logm, eigh
from modes import blocks, gauss


@lru_cache(maxsize=None)
def fock_basis(K, nmax):
    states = [s for s in itertools.product(range(nmax + 1), repeat=K) if sum(s) <= nmax]
    states.sort(key=lambda s: (sum(s), s))
    return tuple(states), {s: i for i, s in enumerate(states)}


def ladder_ops(K, nmax):
    states, index = fock_basis(K, nmax)
    ops = []
    for k in range(K):
        a = np.zeros((len(states), len(states)))
        for i, s in enumerate(states):
            if s[k] > 0:
                t = list(s); t[k] -= 1
                a[index[tuple(t)], i] = math.sqrt(s[k])
        ops.append(a)
    return ops


def quadratic_operator(A, B, K, nmax):
    """Normal-ordered a^dag A a + (B a a + h.c.) on the truncated Fock space."""
    a = ladder_ops(K, nmax)
    H = np.zeros((a[0].shape[0],) * 2, complex)
    for m in range(K):
        for n in range(K):
            H += A[m, n] * a[m].T @ a[n] + B[n, m] * a[n] @ a[m] + np.conj(B[n, m]) * a[m].T @ a[n].T
    return (H + H.conj().T) / 2


def wick_exp(K, nmax, eps, v, s_p):
    A, B = blocks(K, eps, eps, v, s_p)
    a = ladder_ops(K, nmax)
    D = a[0].shape[0]
    X = np.zeros((D, D), complex); NL = np.zeros((D, D), complex)
    Lg = logm(np.eye(K) + A)
    for n in range(K):
        for m in range(K):
            X += np.conj(B[n, m]) * a[m].T @ a[n].T
            NL += Lg[m, n] * a[m].T @ a[n]
    E = expm(X)
    return E @ expm(NL) @ E.conj().T


def wick_clock(K, nmax, eps, s_p, nv=32):
    vs, wv = gauss(eps, 1.0, nv)
    U = sum(w * wick_exp(K, nmax, eps, v, s_p) for v, w in zip(vs, wv))
    U = (U + U.conj().T) / 2
    vals, vecs = eigh(U)
    return U, vals, vecs
