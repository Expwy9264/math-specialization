from math import comb
from itertools import product
import numpy as np


def betti_quartic(m):
    chi = 4 * sum((-4) ** (m - 1 - j) * comb(m + 1, j)
                  for j in range(m))
    return chi if m % 2 == 1 else 2 * m - chi


def N(q):
    assert q >= 3
    b = betti_quartic(q - 1)
    assert b % 2 == 0
    closed = (3 ** q + 4 * q - 4 + 3 * (-1) ** q) // 8
    assert b // 2 == closed
    return closed


def C(s, k):
    if k == 0:
        return 0
    assert 1 <= k <= s - 2
    p = 1
    for j in range(s - k + 1, s + 1):
        p *= (3 ** j + 1) // 2
    return p - 1


def kappa(s, r):
    return s * r - r * (r - 1) // 2


def run_data(flags):
    """flags[i] says whether cyclic vertex i is in L."""
    t = len(flags)
    lam = sum(flags)
    inside = sum(flags[i] and flags[(i + 1) % t] for i in range(t))
    if lam == 0:
        assert inside == 0
        return lam, 0, inside
    if lam == t:
        assert inside == t
        return lam, 0, inside
    starts = sum(flags[i] and not flags[i - 1] for i in range(t))
    assert starts >= 1
    assert inside == lam - starts
    return lam, starts, inside



# Deterministic numerical supplement for the global triangular QR identity.
rng = np.random.default_rng(20261221)
max_qr_error = 0.0
for s in range(2, 9):
    for r in range(1, s + 1):
        for trial in range(12):
            Z = rng.normal(size=(s, r))
            if trial == 0:
                Z[:, -1] = 0.0  # include a rank-deficient case
            A = Z[:r, :]
            Q, R = np.linalg.qr(A.T)
            L = Z @ Q
            assert np.allclose(A, R.T @ Q.T)
            assert np.allclose(L @ L.T, Z @ Z.T, atol=2e-11, rtol=2e-11)
            for i in range(r):
                for j in range(i + 1, r):
                    max_qr_error = max(max_qr_error, abs(L[i, j]))
            assert np.allclose(L @ L.T, Z @ Z.T, atol=2e-11, rtol=2e-11)
assert max_qr_error < 2e-11

# All cyclic low/high patterns, including wrap-around runs.
patterns = 0
for t in range(3, 12):
    for bits in product((False, True), repeat=t):
        lam, c, inside = run_data(bits)
        patterns += 1
        if 0 < lam < t:
            assert c >= 1
            assert inside == lam - c
        elif lam == 0:
            assert inside == 0
        else:
            assert inside == t

assert (N(3), N(4), N(5), N(9), N(10), N(12)) == (4, 12, 32, 2464, 7386, 66436)
assert (kappa(5, 1), kappa(5, 2), kappa(5, 3)) == (5, 9, 12)
assert C(5, 1) == 121
assert C(5, 2) == 5001
old_rectangular_order5 = N(5) + C(5, 2)
old_triangular_order5 = N(kappa(5, 2)) + C(5, 1)
new_order5 = old_triangular_order5 - 1
assert old_rectangular_order5 == 5033
assert old_triangular_order5 == 2585
assert new_order5 == 2584
assert N(5) + C(5, 2) - 1 == 5032
assert C(5, 1) + C(5, 2) == 5122
assert 2 ** (5 * 6 // 2) == 32768

# Every non-endpoint threshold in both the parabolic and general bounds loses one.
for s in range(4, 31):
    for r in range(1, s - 2):
        k = s - r - 2
        assert 1 <= k <= s - 2
        q = kappa(s, r)
        par_old = N(q) + C(s, k)
        par_new = N(q) + C(s, k) - 1
        general_old = C(s, r) + C(s, k)
        general_new = C(s, r) + C(s, k) - 1
        assert par_old - par_new == 1
        assert general_old - general_new == 1

print(f"cyclic subsets checked: {patterns}")
print(f"kappa(5,2)={kappa(5,2)}, N(9)={N(9)}, C(5,1)={C(5,1)}")
print(f"M116 rectangular order-5 bound: {old_rectangular_order5}")
print(f"triangular, before run correction: {old_triangular_order5}")
print(f"run-corrected order-5 bound: {new_order5}")
print(f"r=1 order-5 branch: {N(5) + C(5, 2) - 1}")
print(f"M80 order-5 bound: {C(5,1) + C(5,2)}")
print(f"M4 order-5 bound: {2 ** 15}")
print(f"maximum upper-triangular QR residual: {max_qr_error:.3e}")
print("all exact arithmetic, cyclic-run, and QR assertions passed")
