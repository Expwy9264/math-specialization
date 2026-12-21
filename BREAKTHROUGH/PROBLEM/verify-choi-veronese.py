#!/usr/bin/env python3
"""Exact checks for proof.md; no floating-point arithmetic is used for bounds."""
import sympy as sp


def chi(m):
    return sp.Integer(4) * sum(
        (-4) ** (m - 1 - j) * sp.binomial(m + 1, j)
        for j in range(m)
    )


def betti(m):
    x = chi(m)
    return sp.Integer(x if m % 2 else 2 * m - x)


def n_chern(s):
    assert s >= 3
    value = betti(s - 1) / 2
    assert value.is_integer
    return sp.Integer(value)


def n_closed(s):
    return sp.Integer((3**s + 4 * s - 4 + 3 * (-1) ** s) // 8)


def c(s, k):
    assert 0 <= k <= s - 2
    if k == 0:
        return sp.Integer(0)
    return sp.prod((3**j + 1) // 2 for j in range(s - k + 1, s + 1)) - 1


def m80(s):
    return min(c(s, k) + c(s, s - k - 2) for k in range(s - 1))


def new_bound(s):
    return min(
        (n_closed(s * k) if k else 0) + c(s, s - k - 2)
        for k in range(s - 1)
    )


for s in range(3, 41):
    assert n_closed(s) == n_chern(s), s
    assert n_closed(s) < c(s, 1), s
    for k in range(2, s - 1):
        assert c(s, k) < n_closed(s * k), (s, k)
    combined = min(m80(s), new_bound(s))
    assert combined == min(m80(s), n_closed(s) + c(s, s - 3)), s

print("N_s closed form agrees with M115 for 3 <= s <= 40.")
print("Dominance and simplified total bound checked for every allowed k, s <= 40.")

# Low-rank branch: x = vec(V), W_hat = I_2 tensor W.
a, b, cc, d = sp.symbols("a b c d")
w00, w01, w11 = sp.symbols("w00 w01 w11")
V = sp.Matrix([[a, b], [cc, d]])
W = sp.Matrix([[w00, w01], [w01, w11]])
U = V * V.T
x = sp.Matrix([a, cc, b, d])
What = sp.kronecker_product(sp.eye(2), W)
lhs = sp.expand((x.T * What * x)[0])
rhs = sp.expand((W * U).trace())
assert lhs == rhs
print("Low-rank symbolic inner-product identity: OK.")

# High-rank branch: U_hat = e_1 e_1^T tensor U, with tr(J) = 1.
u00, u01, u11 = sp.symbols("u00 u01 u11")
Uh = sp.Matrix([[u00, u01], [u01, u11]])
J = sp.diag(1, 0)
Uhat = sp.kronecker_product(J, Uh)
lhs_high = sp.expand((Uhat * What).trace())
rhs_high = sp.expand((Uh * W).trace())
assert lhs_high == rhs_high
print("High-rank symbolic inner-product identity: OK.")

assert n_closed(5) == 32
assert c(5, 1) == 121
assert c(5, 2) == 5001
assert m80(5) == 5122
assert new_bound(5) == 5033
print(f"order 5: M80 = {m80(5)}, new total bound = {new_bound(5)}")
print(f"order 4 formula (not new): {new_bound(4)}; M110 substitution gives 50; existing V(4) <= 12 is stronger.")
print("All exact checks passed.")
