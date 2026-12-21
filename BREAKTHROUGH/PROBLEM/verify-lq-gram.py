#!/usr/bin/env python3
"""Exact arithmetic for the vertex bounds and numerical checks of the LQ lemma."""
from math import prod
import numpy as np


def betti_quartic(p):
    chi = 4 * sum((-4) ** (p - 1 - j) * __import__('math').comb(p + 1, j)
                  for j in range(p))
    return chi if p % 2 else 2 * p - chi


def N(m):
    assert m >= 3
    b = betti_quartic(m - 1)
    assert b % 2 == 0
    return b // 2


def C(s, q):
    if q == 0:
        return 0
    assert 1 <= q <= s - 2
    return prod((3 ** j + 1) // 2 for j in range(s - q + 1, s + 1)) - 1


def kdim(s, r):
    return s * r - r * (r - 1) // 2


def m80(s):
    return min(C(s, q) + C(s, s - q - 2) for q in range(s - 1))


def branches(s):
    ans = []
    for r in range(1, s - 1):
        k = kdim(s, r)
        low = min(C(s, r), N(k))
        # M110 is stronger than the generic N_4=12 for rank-one order-4 vertices.
        if s == 4 and r == 1:
            low = min(low, 10)
        high = C(s, s - r - 2)
        ans.append((low + high, r, k, low, high))
    return ans


def check_lq():
    rng = np.random.default_rng(20261221)
    worst_gram = 0.0
    worst_shape = 0.0
    # Explicit rank-deficient/singular-leading-block examples, then random cases.
    cases = [
        np.array([[0., 0.], [1., 0.], [0., 1.]]),
        np.array([[1., 0.], [0., 0.], [0., 0.]]),
        np.array([[0., 0., 0.], [1., 0., 0.], [0., 0., 0.], [0., 1., 0.]]),
        np.zeros((4, 3)),
    ]
    for s, r in [(3, 1), (3, 2), (4, 2), (5, 2), (5, 3), (7, 3), (8, 4)]:
        for rank in range(r + 1):
            for _ in range(8):
                z = rng.normal(size=(s, r))
                if rank < r:
                    z[:, rank:] = 0.0
                cases.append(z)
    for z in cases:
        s, r = z.shape
        q, upper = np.linalg.qr(z[:r, :r].T, mode='complete')
        ell = z @ q
        # A Q = R^T is lower triangular in the leading r-by-r block.
        mask = np.triu(np.ones((r, r), dtype=bool), k=1)
        if r > 1:
            worst_shape = max(worst_shape, float(np.max(np.abs(ell[:r, :r][mask]))))
        worst_gram = max(worst_gram, float(np.max(np.abs(ell @ ell.T - z @ z.T))))
        assert ell.shape == (s, r)
    assert worst_shape < 2e-12, worst_shape
    assert worst_gram < 2e-11, worst_gram
    return len(cases), worst_shape, worst_gram


def main():
    expected_n = {3: 4, 4: 12, 5: 32, 6: 94, 7: 276, 8: 824,
                  9: 2464, 10: 7386, 11: 22148, 12: 66436}
    for m, value in expected_n.items():
        assert N(m) == value, (m, N(m), value)
    for s in range(3, 16):
        for r in range(1, s - 1):
            assert kdim(s, r) == r * (r + 1) // 2 + (s - r) * r
    assert (C(4, 1), C(5, 1), C(5, 2)) == (40, 121, 5001)
    assert [m80(s) for s in range(3, 7)] == [13, 80, 5122, 89058]

    b5 = branches(5)
    best5 = min(b5)
    assert best5 == (2585, 2, 9, 2464, 121), best5
    assert (5033, 1, 5, 32, 5001) in b5
    assert (66436, 3, 12, 66436, 0) in b5
    assert min(branches(4)) == (50, 1, 4, 10, 40)
    assert min(branches(3)) == (4, 1, 3, 4, 0)
    assert min(branches(6))[0] == 66677

    count, shape_error, gram_error = check_lq()
    print('LQ cases:', count)
    print('max leading upper-triangular residual:', shape_error)
    print('max Gram residual:', gram_error)
    print('M80 s=3..6:', [m80(s) for s in range(3, 7)])
    for s in range(3, 11):
        print('s=', s, 'best(total,r,k,low,high)=', min(branches(s)))
    print('order-5 branches:', b5)
    print('all checks passed')


if __name__ == '__main__':
    main()
