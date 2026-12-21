"""Exact finite audits for orthogonal-moment-dual.md.
Run: python3 verify_orthogonal_moment_dual.py
Only rational arithmetic is used. The general proof is in the companion note.
"""
import sympy as sp

X = sp.symbols('X')


def product(terms):
    ans = sp.Integer(1)
    for term in terms:
        ans *= term
    return sp.expand(ans)


def coefficient_vector(poly, degree):
    poly = sp.Poly(sp.expand(poly), X)
    return [poly.coeff_monomial(X**j) for j in range(degree + 1)]


def audit_spectrum(nodes):
    nodes = [sp.Rational(z) for z in nodes]
    t = len(nodes)
    r = t - 2
    d = (r - 1) // 2
    f = product(X - z for z in nodes)
    fp = sp.diff(f, X)
    edges = [(j, j + 1) for j in range(t - 1)] + [(0, t - 1)]
    checks = 0

    # All lower-edge quadratics span R_{<=2}[X].
    quadratic_rows = []
    for a, b in edges[:-1]:
        q = sp.expand((X - nodes[a]) * (X - nodes[b]))
        quadratic_rows.append(coefficient_vector(q, 2))
    assert sp.Matrix(quadratic_rows).rank() == 3
    checks += 1

    # Check both parity branches of the base positive interpolant's degree and
    # node values on every lower and upper edge.
    for a, b in edges:
        kept = [i for i in range(t) if i not in (a, b)]
        p = product(X - nodes[i] for i in kept)
        pp = sp.diff(p, X)
        h = sp.Integer(0)
        for zero_based, i in enumerate(kept):
            others = [nodes[k] for k in kept if k != i]
            sign = (-1) ** (r - zero_based - 1)
            h += sign * product(X - z for z in others)
        h = sp.expand(h)
        assert sp.degree(h, X) == 2 * d
        assert sp.LC(h, X) > 0
        for i in kept:
            assert sp.simplify(h.subs(X, nodes[i]) - abs(pp.subs(X, nodes[i]))) == 0
            checks += 1
        checks += 2

    for D in range(r - 1):
        L = r - 2 - D
        rows = []
        for a, b in edges:
            q = sp.expand((X - nodes[a]) * (X - nodes[b]))
            for j in range(D + 1):
                # On T_e, X^j Q_e/f' = X^j/p_e'. At the two endpoints the
                # extended summand is zero because Q_e vanishes there.
                rows.append([
                    sp.simplify(nodes[i] ** j * q.subs(X, nodes[i]) / fp.subs(X, nodes[i]))
                    for i in range(t)
                ])
        A = sp.Matrix(rows)
        assert A.rank() == D + 3
        checks += 1

        low_vandermonde = sp.Matrix([
            [nodes[i] ** ell for ell in range(L + 1)] for i in range(t)
        ])
        assert low_vandermonde.rank() == L + 1
        assert A * low_vandermonde == sp.zeros(A.rows, L + 1)
        checks += 2

        # Every exact common relation is a polynomial evaluation of degree <=L.
        full_vandermonde = sp.Matrix([
            [nodes[i] ** ell for ell in range(t)] for i in range(t)
        ])
        null = A.nullspace()
        assert len(null) == L + 1
        for relation in null:
            coefficients = full_vandermonde.LUsolve(relation)
            assert all(sp.simplify(coefficients[j, 0]) == 0
                       for j in range(L + 1, t))
            checks += 1
        print('  D,L,rank(A),nullity =', (D, L, D + 3, len(null)))
    return checks


def main():
    spectra = [
        [-3, -1, 0, 2, 5],
        [-4, -2, -1, 1, 3, 6],
        [-5, -3, -1, 0, 2, 4, 7],
        [-6, -4, -2, -1, 1, 3, 5, 8],
    ]
    total = 0
    for nodes in spectra:
        print('spectrum:', nodes)
        count = audit_spectrum(nodes)
        print('  exact checks:', count)
        total += count
    print('PASS:', total, 'exact checks; all edges, all D, and both parities')


if __name__ == '__main__':
    main()
