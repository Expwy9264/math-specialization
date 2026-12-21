#!/usr/bin/env python3
"""Exact arithmetic checks and numerical QL checks for ql-gauge-betti.md."""
from math import comb
import numpy as np
import sympy as sp


def chi(m):
    return 4 * sum((-4) ** (m - 1 - j) * comb(m + 1, j)
                   for j in range(m))


def betti(m):
    c = chi(m)
    return c if m % 2 else 2 * m - c


def betti_closed(m):
    return (3 ** (m + 1) + 4 * m - 3 * (-1) ** m) // 4


def N(q):
    numerator = 3 ** q + 4 * q - 4 + 3 * (-1) ** q
    assert numerator % 8 == 0
    return numerator // 8


def M(s, r):
    return s * r - r * (r - 1) // 2


def C(s, k):
    if k == 0:
        return 0
    assert 1 <= k <= s - 2
    ans = 1
    for j in range(s - k + 1, s + 1):
        ans *= (3 ** j + 1) // 2
    return ans - 1


def threshold(s, r):
    return min(C(s, r), N(M(s, r))) + C(s, s - r - 2)


def old_threshold(s, r):
    return C(s, r) + C(s, s - r - 2)


def rectangular_threshold(s, r):
    return N(s * r) + C(s, s - r - 2)


# Chern-class/Betti identities and monotonicity.
for m in range(2, 61):
    assert chi(m) == ((-1) ** (m + 1) * 3 ** (m + 1) + 4 * m + 3) // 4
    assert betti(m) == betti_closed(m)
for q in range(3, 201):
    assert N(q) * 2 == betti(q - 1) if q <= 61 else True
    assert M(q, 1) == q
    if q >= 4:
        assert N(q) > N(q - 1)
for s in range(3, 41):
    for r in range(1, s - 1):
        assert M(s, r) == sum(range(s - r + 1, s + 1))
        assert M(s, r) <= s * r
        assert N(M(s, r)) <= N(s * r)
        assert threshold(s, r) <= old_threshold(s, r)
        assert threshold(s, r) <= rectangular_threshold(s, r)

# Exact finite-order values quoted in the report.
assert [N(q) for q in (3, 4, 5, 9, 11, 12)] == [4, 12, 32, 2464, 22148, 66436]
assert C(5, 1) == 121 and C(5, 2) == 5001
assert C(6, 1) == 364 and C(6, 2) == 44529
assert M(5, 2) == 9 and M(6, 2) == 11
order5 = [(r, threshold(5, r)) for r in range(1, 4)]
order6 = [(r, threshold(6, r)) for r in range(1, 5)]
assert order5 == [(1, 5033), (2, 2585), (3, 66436)]
assert min(v for _, v in order5) == 2585
assert min(v for _, v in order6) == 66677
assert min(old_threshold(5, r) for r in range(1, 4)) == 5122
assert min(rectangular_threshold(5, r) for r in range(1, 4)) == 5033
assert min(old_threshold(6, r) for r in range(1, 5)) == 89058
assert min(threshold(4, r) for r in range(1, 3)) == 52
assert 10 + C(4, 1) == 50  # optional M110 rank-one refinement

# Numerical illustration of the exact QR/QL argument, including singular cases.
rng = np.random.default_rng(20261221)
max_gram_error = 0.0
max_triangle_error = 0.0
for s in range(2, 10):
    for r in range(1, s + 1):
        for deficient in (False, True):
            for _ in range(8):
                y = rng.normal(size=(s, r))
                if deficient:
                    y[:, -1] = 0.0
                    if r >= 2:
                        y[:, -2] = y[:, 0]
                    # Make the selected r-by-r row block singular as well.
                    y[:r, :] = 0.0
                u = y @ y.T
                q, upper = np.linalg.qr(y[:r, :].T)
                yql = y @ q
                gram_error = np.linalg.norm(yql @ yql.T - u, ord='fro')
                triangle_error = np.linalg.norm(np.triu(yql[:r, :], k=1), ord='fro')
                max_gram_error = max(max_gram_error, float(gram_error))
                max_triangle_error = max(max_triangle_error, float(triangle_error))
                assert gram_error < 1e-9
                assert triangle_error < 1e-9

print('Betti/Chern closed forms: verified for 2 <= m <= 60.')
print('N_q monotonicity and QL dimension arithmetic: verified for 3 <= q <= 200, 3 <= s <= 40.')
print('order 5 thresholds (r, bound):', order5, '; best = 2585.')
print('order 6 thresholds (r, bound):', order6, '; best = 66677.')
print('M80 order-5/order-6 minima: 5122 / 89058.')
print('Rectangular Cholesky-Betti order-5 minimum: 5033.')
print('order-4 QL bound: 52; with M110 rank-one bound: 50.')
print('Maximum QL Gram error:', max_gram_error)
print('Maximum QL strict-upper-triangle error:', max_triangle_error)
print('All assertions passed.')
