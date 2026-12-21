#!/usr/bin/env python3
"""Exact checks for the general finite real Moebius sign criterion.

Only the new six-point example is computed as a matrix. The general theorem
is proved in mobius_finite_group.md; permutation loops are finite checks.
"""
from itertools import combinations
import sympy as sp
from sympy.combinatorics import Permutation


def positive_root(a):
    a = [sp.nsimplify(z) for z in a]
    n = len(a)
    L = sp.zeros(n)
    for j in range(n - 1):
        for i in range(n):
            L[i, j] = sp.sqrt((a[i] - a[j]) * (a[i] - a[j + 1]))
    for i in range(n):
        L[i, n - 1] = sp.sqrt((a[i] - a[0]) * (a[-1] - a[i]))
    return L


def induced_edge_permutation(rho):
    n = len(rho)
    edges = [frozenset((j, (j + 1) % n)) for j in range(n)]
    sigma = []
    for j in range(n):
        image = frozenset((rho[j], rho[(j + 1) % n]))
        sigma.append(edges.index(image))
    return sigma


def restricted_signature(p, S):
    T = sorted(S)
    assert {p[i] for i in T} == set(T)
    return Permutation([T.index(p[i]) for i in T]).signature()


def invariant_subsets(p):
    out = []
    for r in range(len(p) + 1):
        for S in combinations(range(len(p)), r):
            if {p[i] for i in S} == set(S):
                out.append(set(S))
    return out


def check_permutation_formulas():
    for n in range(3, 31):
        for k in range(n):
            rot = [(i + k) % n for i in range(n)]
            rot_e = induced_edge_permutation(rot)
            assert rot_e == [(j + k) % n for j in range(n)]
            assert Permutation(rot).signature() * Permutation(rot_e).signature() == 1

            ref = [(k - i) % n for i in range(n)]
            ref_e = induced_edge_permutation(ref)
            assert ref_e == [(k - 1 - j) % n for j in range(n)]
            got = Permutation(ref).signature() * Permutation(ref_e).signature()
            assert got == (-1 if n % 2 == 0 else 1)

    for n in range(3, 9):
        for k in range(n):
            for kind in ("rotation", "reversal"):
                if kind == "rotation":
                    rho = [(i + k) % n for i in range(n)]
                else:
                    rho = [(k - i) % n for i in range(n)]
                sigma = induced_edge_permutation(rho)
                rows = invariant_subsets(rho)
                cols = invariant_subsets(sigma)
                for I in rows:
                    for J in cols:
                        if len(I) != len(J):
                            continue
                        chi = restricted_signature(rho, I) * restricted_signature(sigma, J)
                        if chi == -1:
                            assert n % 2 == 0 and kind == "reversal"
                            assert len(I) % 2 == 0
    print("PASS: all rotation/reversal edge signs for 3 <= n <= 30")
    print("PASS: exhaustive stable-minor sign audit for 3 <= n <= 8")


def check_new_six_point_example():
    a = list(map(sp.Rational, [-1, sp.Rational(1, 3), sp.Rational(1, 2), 1, 2, 3]))
    n = 6
    assert [sp.simplify(1 / z) for z in a] == [a[0], a[5], a[4], a[3], a[2], a[1]]
    rho = [0, 5, 4, 3, 2, 1]
    sigma = induced_edge_permutation(rho)
    assert sigma == [5, 4, 3, 2, 1, 0]

    candidate = lambda z: sp.simplify((-23 * z + 13) / (-7 * z + 5))
    assert [candidate(a[i]) for i in range(3)] == [a[5], a[4], a[3]]
    assert candidate(a[3]) == 5 and candidate(a[3]) != a[2]
    print("PASS: tau(x)=1/x fixes two vertices and is not a sorted reversal")
    print("PASS: no sorted-reversing Moebius symmetry exists (T(1)=5, not 1/2)")

    L = positive_root(a)
    R, C = sp.zeros(n), sp.zeros(n)
    for i in range(n):
        R[i, rho[i]] = 1
    for j in range(n):
        C[sigma[j], j] = 1

    r = [1 / abs(z) for z in a]
    c = []
    for j in range(n):
        b = a[(j + 1) % n]
        c.append(1 / sp.sqrt(abs(a[j] * b)))
    D1, D2 = sp.diag(*r), sp.diag(*c)
    assert sp.simplify(R * L * C - D1 * L * D2) == sp.zeros(n)
    assert Permutation(rho).signature() * Permutation(sigma).signature() == -1
    assert sp.simplify(L.det()) == 0
    assert L.rank() == 5
    minor = sp.factor(L[:5, :5].det())
    assert minor != 0
    print("PASS: RLC=D1 L D2, det L=0, rank L=5")
    print("Nonzero 5x5 minor (delete last row and column):", minor)

    U = sp.Matrix.hstack(*L.columnspace())
    V = U.LUsolve(L).T
    assert U.shape == (6, 5) and V.shape == (6, 5)
    assert U.rank() == V.rank() == 5
    assert sp.simplify(U * V.T - L) == sp.zeros(n)
    X = [U[i, :].T * U[i, :] for i in range(n)]
    W = [V[j, :].T * V[j, :] for j in range(n)]
    M = L.applyfunc(lambda z: sp.simplify(z ** 2))
    for mat in X + W:
        assert mat.rank() == 1
    for i in range(n):
        for j in range(n):
            assert sp.simplify(sp.trace(X[i] * W[j]) - M[i, j]) == 0
    print("PASS: L=UV^T and all 36 double-rank-one slack identities")

    moments = sp.Matrix([[1] * n, a, [z ** 2 for z in a]])
    x, y = sp.symbols("x y", real=True)
    particular = sp.Matrix.vstack(
        moments[:, :3].inv() * sp.Matrix([1, x, y]), sp.zeros(n - 3, 1))
    K = sp.Matrix.hstack(*moments.nullspace())
    assert K.shape == (6, 3) and K.rank() == 3
    u = sp.symbols("u0:3", real=True)
    weights = particular + K * sp.Matrix(u)
    assert sp.simplify(moments * weights - sp.Matrix([1, x, y])) == sp.zeros(3, 1)
    pencil = sum((weights[i] * X[i] for i in range(n)), sp.zeros(5))
    assert pencil.shape == (5, 5)
    for j in range(n - 1):
        got = sp.expand(sum(weights[i] * M[i, j] for i in range(n)))
        expected = y - (a[j] + a[j + 1]) * x + a[j] * a[j + 1]
        assert sp.simplify(got - expected) == 0
    got = sp.expand(sum(weights[i] * M[i, n - 1] for i in range(n)))
    expected = -y + (a[0] + a[-1]) * x - a[0] * a[-1]
    assert sp.simplify(got - expected) == 0
    print("PASS: complete order-5 pencil, three auxiliaries, all six edge forms")

    beta = sp.Matrix([sp.Rational(1, 6)] * n)
    xy = moments * beta
    alpha_at = particular.subs({x: xy[1], y: xy[2]})
    sol = K.LUsolve(beta - alpha_at)
    assert sp.simplify(alpha_at + K * sol - beta) == sp.zeros(n, 1)
    lifted = sum((beta[i] * X[i] for i in range(n)), sp.zeros(5))
    at_centroid = sp.simplify(pencil.subs({x: xy[1], y: xy[2]}))
    at_centroid = sp.simplify(at_centroid.subs(dict(zip(u, sol))))
    assert sp.simplify(at_centroid - lifted) == sp.zeros(5)
    slater = sp.simplify(sum(X, sp.zeros(5)) / 6)
    assert sp.simplify(slater - U.T * U / 6) == sp.zeros(5)
    _, D = slater.LDLdecomposition()
    diagonal = [sp.simplify(D[i, i]) for i in range(5)]
    assert all(d.is_positive for d in diagonal), diagonal
    print("PASS: exact centroid fibre and positive Slater LDL")
    print("Slater LDL diagonal:", diagonal)


if __name__ == "__main__":
    check_permutation_formulas()
    check_new_six_point_example()
    print("ALL EXACT CHECKS PASSED")
