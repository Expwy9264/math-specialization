#!/usr/bin/env python3
"""Checks for the arithmetic covariant SOS/lift construction.

Exact SymPy part: the Chebyshev tangent-remainder identity and its factor
(y-x)^2. Numerical part: independent all-edge PSD certificates and full
pencils for regular 12/27-gons and non-regular dihedral 8/18-gons.
The proof does not rely on the numerical SDP solves.
"""
import numpy as np
import sympy as sp
import cvxpy as cp
from scipy.linalg import null_space


def prime_factors(n):
    out = []
    p = 2
    while p * p <= n:
        while n % p == 0:
            out.append(p)
            n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        out.append(n)
    return out


def exact_identity_checks():
    x, y = sp.symbols("x y")
    for p in range(2, 9):
        T = sp.chebyshevt(p, x)
        E = sp.expand(sp.chebyshevt(p, y) - T - sp.diff(T, x) * (y - x))
        Q, rem = sp.div(E, (y - x) ** 2, y)
        assert sp.expand(rem) == 0
        assert sp.degree(Q, y) == p - 2
        U = sp.chebyshevu(p - 1, x)
        E2 = sp.expand(p * U * (x - y) - (T - sp.chebyshevt(p, y)))
        assert sp.expand(E - E2) == 0
        if p == 2:
            assert sp.simplify(Q - 2) == 0
    print("exact Chebyshev identities: p=2,...,8 passed")


def regular_data(N):
    theta = 2 * np.pi * np.arange(N) / N
    delta = np.pi / N
    phi = (2 * np.arange(N) + 1) * np.pi / N
    if N % 2 == 0:
        factors = prime_factors(N // 2)
        terminal = None
    else:
        terminal = max(prime_factors(N))
        factors = prime_factors(N // terminal)
    frequencies = []
    M = 1
    for p in factors:
        frequencies.extend(M * j for j in range(1, p))
        M *= p
    if terminal is not None:
        frequencies.extend(M * j for j in range(1, (terminal + 1) // 2))
    return theta, delta, phi, sorted(set(frequencies))


def dihedral_data(n, u):
    theta = np.array([s * u + 2 * np.pi * k / n
                      for k in range(n) for s in (-1, 1)])
    delta = np.array([u if e % 2 == 0 else np.pi / n - u
                      for e in range(2 * n)])
    phi = np.array([0 if e % 2 == 0 else np.pi / n
                    for e in range(2 * n)]) + np.repeat(
                        2 * np.pi * np.arange(n) / n, 2)
    frequencies = []
    M = 1
    for p in prime_factors(n):
        frequencies.extend(M * j for j in range(1, p))
        M *= p
    return theta, delta, phi, sorted(set(frequencies))


def harmonic_matrix(theta, frequencies):
    cols = [np.ones(len(theta))]
    for nu in frequencies:
        cols.extend([np.sqrt(2) * np.cos(nu * theta),
                     np.sqrt(2) * np.sin(nu * theta)])
    return np.array(cols).T


def solve_case(name, theta, delta, phi, frequencies):
    N = len(theta)
    B = harmonic_matrix(theta, frequencies)
    assert B.shape == (N, 1 + 2 * len(frequencies))
    assert np.linalg.matrix_rank(B, tol=1e-9) == B.shape[1]
    U = [np.outer(b, b) for b in B]
    Qs = []
    max_slack_error = 0.0
    min_eig = np.inf
    for e in range(N):
        d = delta[e] if np.ndim(delta) else delta
        h = np.cos(d) - np.cos(theta - phi[e])
        assert h.min() > -1e-10
        s = B.shape[1]
        Q = cp.Variable((s, s), symmetric=True)
        constraints = [Q >> 0]
        constraints += [B[i] @ Q @ B[i] == h[i] for i in range(N)]
        prob = cp.Problem(cp.Minimize(0), constraints)
        prob.solve(solver="CLARABEL", tol_gap_abs=2e-9,
                   tol_feas=2e-9, max_iter=250)
        if prob.status not in ("optimal", "optimal_inaccurate"):
            raise RuntimeError(f"{name}, edge {e}: {prob.status}")
        Qv = np.array(Q.value)
        Qs.append(Qv)
        got = np.einsum("ij,ij->i", B @ Qv, B)
        max_slack_error = max(max_slack_error, float(np.max(np.abs(got - h))))
        min_eig = min(min_eig, float(np.linalg.eigvalsh(Qv)[0]))
    assert max_slack_error < 2e-6, max_slack_error
    assert min_eig > -2e-6, min_eig

    XY = np.column_stack([np.cos(theta), np.sin(theta)])
    A = np.column_stack([np.ones(N), XY]).T
    C = A.T @ np.linalg.inv(A @ A.T)
    Z = null_space(A)
    X0 = sum(C[i, 0] * U[i] for i in range(N))
    Xx = sum(C[i, 1] * U[i] for i in range(N))
    Xy = sum(C[i, 2] * U[i] for i in range(N))
    Xu = [sum(Z[i, j] * U[i] for i in range(N)) for j in range(Z.shape[1])]
    max_pencil_error = 0.0
    for e, Q in enumerate(Qs):
        d = delta[e] if np.ndim(delta) else delta
        target = (np.cos(d), -np.cos(phi[e]), -np.sin(phi[e]))
        got = (np.sum(X0 * Q), np.sum(Xx * Q), np.sum(Xy * Q))
        max_pencil_error = max(max_pencil_error,
                               float(np.max(np.abs(np.array(got) - target))))
        assert all(abs(np.sum(Xa * Q)) < 2e-6 for Xa in Xu)
    assert max_pencil_error < 2e-6, max_pencil_error
    Slater = sum(U) / N
    slater_min = float(np.linalg.eigvalsh(Slater)[0])
    assert slater_min > 1e-8
    print(f"{name}: N={N}, order={B.shape[1]}, aux={Z.shape[1]}, "
          f"frequencies={frequencies}")
    print(f"  all edges passed; slack err={max_slack_error:.2e}, "
          f"pencil err={max_pencil_error:.2e}, min Gram eig={min_eig:.2e}, "
          f"Slater eig={slater_min:.3e}")


if __name__ == "__main__":
    exact_identity_checks()
    for N in (12, 27):
        solve_case(f"regular {N}", *regular_data(N))
    for n, u in ((4, 0.31), (9, 0.10)):
        solve_case(f"dihedral n={n}, u={u}", *dihedral_data(n, u))
    print("all checks passed")
