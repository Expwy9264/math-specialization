#!/usr/bin/env python3
"""Checks for dimension-optimal.md. Algebraic proofs do not depend on numerics."""
from math import prod
import numpy as np
import sympy as sp


def chi(m):
    return 4 * sum((-4) ** (m - 1 - j) * sp.binomial(m + 1, j)
                   for j in range(m))


def n_chern(q):
    m = q - 1
    total = chi(m) if m % 2 else 2 * m - chi(m)
    assert total % 2 == 0
    return sp.Integer(total // 2)


def n_closed(q):
    return sp.Integer((3 ** q + 4 * q - 4 + 3 * (-1) ** q) // 8)


def dim(s, r):
    return s * r - r * (r - 1) // 2


def c_bound(s, r):
    if r == 0:
        return 0
    return prod((3 ** j + 1) // 2
                for j in range(s - r + 1, s + 1)) - 1


for q in range(3, 61):
    assert n_chern(q) == n_closed(q), q

for s in range(3, 51):
    for r in range(1, s - 1):
        q = dim(s, r)
        if r <= 3:
            assert n_closed(q) < c_bound(s, r), (s, r)
        else:
            assert c_bound(s, r) < n_closed(q), (s, r)

# Exact polynomial identities used for r=2,3.
x, q = sp.symbols('x q', positive=True)
assert sp.expand((x + 1) * (3 * x + 1)) == 3 * x ** 2 + 4 * x + 1
assert sp.expand((x + 1) * (3 * x + 1) * (9 * x + 1)) == 27 * x ** 3 + 39 * x ** 2 + 13 * x + 1

assert dim(5, 2) == 9 and n_closed(9) == 2464 and c_bound(5, 1) == 121
assert n_closed(9) + c_bound(5, 1) == 2585
assert n_closed(11) + c_bound(6, 2) == 66677

# Floating-point sanity check of the global QR step, including singular blocks.
rng = np.random.default_rng(20261221)
for s in range(2, 9):
    for r in range(1, s + 1):
        rows = np.arange(r)
        for trial in range(12):
            y = rng.integers(-3, 4, size=(s, r)).astype(float)
            if trial % 3 == 0 and r > 1:
                y[:, -1] = y[:, 0]
            q0, upper = np.linalg.qr(y[rows, :].T)
            ell = y @ q0
            assert np.allclose(ell[rows, :], upper.T, atol=1e-9)
            assert np.allclose(np.triu(ell[rows, :], 1), 0, atol=1e-9)
            assert np.allclose(ell @ ell.T, y @ y.T, atol=1e-8)

print("Chern/closed N_q: exact for 3 <= q <= 60")
print("comparison (8): exact for 3 <= s <= 50 and all 1 <= r <= s-2")
print("order-5 r=2 bound: 2585; order-6 r=2 bound: 66677")
print("QR triangular-Gram identities: numerical sanity checks passed")
