#!/usr/bin/env python3
"""Exact checks for the positive-atomic power-sum rigidity theorem.

Only integer/rational SymPy operations are used. The general proof is in
atomic-moment-rigidity.md; these checks exercise its linear-algebra identities.
"""
import sympy as sp

X, x, y = sp.symbols("X x y")
ROOTS = [0, 2, 3, 7, 11, 18, 29, 47, 76, 123]


def coefficients(poly, t):
    poly = sp.Poly(sp.expand(poly), X)
    return sp.Matrix([poly.coeff_monomial(X**j) for j in range(t)])


def check_t(t):
    roots = ROOTS[:t]
    p = [sp.expand(sum(a**m for a in roots)) for m in range(2 * t + 1)]
    G = sp.Matrix(3, 3, lambda a, b: p[a + b])
    assert G.det() != 0

    # alpha_j(T) is the coefficient of (1,x,y)_j in alpha(T;x,y).
    alpha_cols = sp.Matrix([[1, X, X**2]]) * G.inv()
    alphas = [sp.expand(alpha_cols[j]) for j in range(3)]
    for z in ((1, 0, 0), (0, 1, 0), (0, 0, 1),
              (1, sp.Integer(17), sp.Integer(29))):
        alpha = sum(z[j] * alphas[j] for j in range(3))
        moments = [sp.expand(sum(alpha.subs(X, a) * a**j for a in roots))
                   for j in range(3)]
        assert moments == list(z)

    # N = {kappa of degree < t : tau(kappa)=tau(X*kappa)=tau(X^2*kappa)=0}.
    moment_map = sp.Matrix(3, t, lambda a, b: p[a + b])
    n_basis = moment_map.nullspace()
    assert len(n_basis) == t - 3
    n_polys = [sum(v[j] * X**j for j in range(t)) for v in n_basis]

    # The alpha directions and N form the whole degree-<t function space.
    full_basis = sp.Matrix.hstack(*([coefficients(a, t) for a in alphas] + n_basis))
    assert full_basis.rank() == t
    assert sp.Matrix.hstack(*n_basis).rank() == t - 3

    # Every vertex Dirac vector has a positive-atomic polynomial representative.
    for j, root in enumerate(roots):
        lagrange = sp.prod((X - roots[k]) / sp.Integer(root - roots[k])
                           for k in range(t) if k != j)
        lagrange = sp.expand(lagrange)
        alpha_vertex = sp.expand(alphas[0] + root * alphas[1] + root**2 * alphas[2])
        delta = coefficients(lagrange - alpha_vertex, t)
        n_matrix = sp.Matrix.hstack(*n_basis)
        # The nullspace basis has full column rank, so this normal-equation
        # solve is exact and unique (the matrix has rational entries).
        u = (n_matrix.T * n_matrix).inv() * n_matrix.T * delta
        assert n_matrix * u == delta
        c = sp.expand(alpha_vertex + sum(u[k] * n_polys[k] for k in range(t - 3)))
        assert sp.expand(c - lagrange) == 0
        values = [sp.simplify(c.subs(X, a)) for a in roots]
        expected = [1 if k == j else 0 for k in range(t)]
        assert values == expected
        assert all(v >= 0 for v in values)

    # This is the dimension count behind the lower bound m >= t-3.
    assert len(alphas) == 3 and len(n_basis) == t - 3
    assert full_basis.rank() - len(n_basis) == 3
    return t, G.det(), full_basis.rank()


def main():
    for t in range(4, 11):
        degree, det_g, rank = check_t(t)
        print(f"t={t}: rank(alpha,N)={rank}, dim N={t-3}, det G={det_g}")
    print("PASS: exact moment, Lagrange-vertex, full-rank, and nonnegative Dirac checks")


if __name__ == "__main__":
    main()
