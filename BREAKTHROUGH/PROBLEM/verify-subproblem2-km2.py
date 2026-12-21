#!/usr/bin/env python3
"""Exact checks for km2-final.md.  No numerical SDP or root approximation is used."""
import itertools
import sympy as sp

Z = sp.symbols("Z")


def principal_minors(M):
    n = M.rows
    ans = []
    for k in range(1, n + 1):
        for I in itertools.combinations(range(n), k):
            ans.append(sp.factor(M.extract(I, I).det()))
    return ans


def is_psd_numeric(M):
    return all(sp.simplify(v) >= 0 for v in principal_minors(M))


def elementary_root_equations(g, roots):
    t = len(roots)
    coeff = [sp.expand(g).coeff(Z, nu) for nu in range(t)]
    lhs = [sp.expand(sp.prod(Z - a for a in roots)).coeff(Z, nu)
           for nu in range(t)]
    assert all(sp.simplify(a - b) == 0 for a, b in zip(coeff, lhs))
    return coeff


def slack_matrix(roots):
    t = len(roots)
    S = sp.zeros(t)
    for i, ai in enumerate(roots):
        for j in range(t - 1):
            aj, aj1 = roots[j], roots[j + 1]
            S[i, j] = sp.expand((ai - aj) * (ai - aj1))
        S[i, t - 1] = sp.expand((ai - roots[0]) * (roots[-1] - ai))
    return S


def check_slack_identities(roots):
    x, y = sp.symbols("x y")
    t = len(roots)
    S = slack_matrix(roots)
    for i, ai in enumerate(roots):
        for j in range(t - 1):
            aj, aj1 = roots[j], roots[j + 1]
            ell = y - (aj + aj1) * x + aj * aj1
            assert sp.expand(ell.subs({x: ai, y: ai**2}) - S[i, j]) == 0
        ell_top = (roots[0] + roots[-1]) * x - roots[0] * roots[-1] - y
        assert sp.expand(ell_top.subs({x: ai, y: ai**2}) - S[i, t - 1]) == 0
    assert all(v >= 0 for v in S)
    # The direct diagonal factorization has left span at most three.
    a = sp.symbols("a")
    for j in range(t - 1):
        aj, aj1 = roots[j], roots[j + 1]
        column = sp.Matrix([S[i, j] for i in range(t)])
        expected = sp.Matrix([sp.expand((a - aj) * (a - aj1)).coeff(a, k)
                              for k in range(3)])
        # Every column is coefficient-wise affine in (1,a,a^2).
        assert expected[0] == aj * aj1
        assert expected[1] == -(aj + aj1)
        assert expected[2] == 1
        assert column == sp.Matrix([sp.expand((ai - aj) * (ai - aj1))
                                    for ai in roots])
    # The explicit (t,0) factorization used to terminate the finite search.
    Us = [sp.diag(*list(S.row(i))) for i in range(t)]
    Ws = [sp.zeros(t) for _ in range(t)]
    for j in range(t):
        Ws[j][j, j] = 1
    for i in range(t):
        for j in range(t):
            assert sp.expand(sp.trace(Us[i]*Ws[j]) - S[i, j]) == 0
    pairs = [(i, j) for i in range(t) for j in range(i, t)]
    vech_matrix = sp.Matrix([[U[idx] for U in Us] for idx in pairs])
    assert vech_matrix.rank() == 3
    return S


def hankel_from_roots_and_weights(roots, weights):
    t = len(roots)
    assert len(weights) == t and sum(weights) == 1
    u = [sum(w * a**k for a, w in zip(roots, weights))
         for k in range(2 * t - 1)]
    H = sp.Matrix(t, t, lambda i, j: u[i + j])
    return u, H


def check_hankel(roots, g, weight_sets):
    t = len(roots)
    gcoeff = [sp.expand(g).coeff(Z, nu) for nu in range(t)]
    for weights in weight_sets:
        u, H = hankel_from_roots_and_weights(roots, weights)
        # Recurrence (5), independently checked against the atomic moments.
        for j in range(t - 1):
            rhs = -sum(gcoeff[nu] * u[j + nu] for nu in range(t))
            assert sp.simplify(u[j + t] - rhs) == 0
        assert is_psd_numeric(H)
        support_rank = sum(w != 0 for w in weights)
        assert H.rank() == support_rank
        if all(w > 0 for w in weights):
            assert H.det() > 0       # the strict (Slater) witness
        # Sum of rank-one moment matrices.
        H2 = sum((w * sp.Matrix(t, 1, [a**i for i in range(t)])
                  * sp.Matrix(1, t, [a**j for j in range(t)])
                  for a, w in zip(roots, weights)), sp.zeros(t))
        assert sp.simplify(H - H2) == sp.zeros(t)
    return True


def check_repeated_characteristic(diagonal, expected_roots):
    A = sp.diag(*diagonal)
    chi = sp.Poly((Z * sp.eye(len(diagonal)) - A).det(), Z).as_expr()
    g = sp.cancel(chi / sp.gcd(chi, sp.diff(chi, Z)))
    roots = list(expected_roots)
    assert sp.expand(g - sp.prod(Z - a for a in roots)) == 0
    elementary_root_equations(g, roots)
    t = len(roots)
    weights = [sp.Rational(1, t)] * t
    check_hankel(roots, g, [weights])
    return g


def check_degenerate_two_point():
    x, y, b, c, w = sp.symbols("x y b c w", real=True)
    M = sp.Matrix([[1, x, w], [x, b*x-c, 0], [w, 0, 0]])
    a1, a2 = sp.Rational(-2), sp.Rational(3)
    bv, cv = a1 + a2, a1 * a2
    # Exhaust a rational grid: compare the principal-minor test to the segment.
    for xv in [sp.Rational(k, 2) for k in range(-6, 9)]:
        for yv in [sp.Rational(k, 2) for k in range(-3, 14)]:
            wv = yv - bv*xv + cv
            Mv = sp.simplify(M.subs({x: xv, y: yv, b: bv, c: cv, w: wv}))
            actual = is_psd_numeric(Mv)
            expected = (wv == 0 and (xv-a1)*(a2-xv) >= 0)
            assert actual == expected, (xv, yv, actual, expected)
    # t=1 point matrix.
    av = sp.Rational(2)
    P = sp.Matrix([[x-av, y-av**2], [y-av**2, av-x]])
    for xv in range(0, 5):
        for yv in range(1, 8):
            actual = is_psd_numeric(P.subs({x: xv, y: yv}))
            assert actual == (xv == av and yv == av**2)


def check_nonrational_hermitian_spectrum():
    # A has entries in Q but eigenvalues -sqrt(2), +sqrt(2), 2.
    B = sp.Matrix([[1, 1], [1, -1]])
    A = sp.diag(B, sp.Matrix([[2]]), sp.Matrix([[2]]))
    chi = sp.Poly((Z*sp.eye(A.rows)-A).det(), Z).as_expr()
    g = sp.cancel(chi / sp.gcd(chi, sp.diff(chi, Z)))
    roots = [-sp.sqrt(2), sp.sqrt(2), sp.Integer(2)]
    assert sp.expand(g - sp.prod(Z-a for a in roots)) == 0
    check_hankel(roots, g, [[sp.Rational(1, 3)]*3])
    assert all(coeff.is_rational for coeff in sp.Poly(g, Z).all_coeffs())


def check_order_three_determinant():
    a, b, c, d, e, f, g, h, i = sp.symbols("a b c d e f g h i", positive=True)
    M = sp.Matrix([[0, a, b, c], [0, 0, d, e],
                   [f, 0, 0, g], [h, i, 0, 0]])
    assert sp.expand(M.det() - (-a*d*g*h + b*e*f*i - c*d*f*i)) == 0
    # If det M=0, set u=adgh and v=cdfi; then befi=u+v.
    # Strict concavity prevents sqrt(u+v)=±sqrt(u)±sqrt(v).
    u, v = sp.symbols("u v", positive=True)
    gap = sp.simplify((sp.sqrt(u) + sp.sqrt(v))**2 - (u+v))
    gap2 = sp.simplify((u+v) - (sp.sqrt(u) - sp.sqrt(v))**2)
    assert gap == 2*sp.sqrt(u*v) and gap.is_positive
    assert gap2 == 2*sp.sqrt(u*v) and gap2.is_positive


def main():
    count = 0
    for roots in [(-2, 0, 1), (-3, -1, 2), (-2, -1, 0, 2),
                  (0, 1, 3, 4, 5)]:
        roots = tuple(sp.Rational(a) for a in roots)
        g = sp.expand(sp.prod(Z-a for a in roots))
        elementary_root_equations(g, roots)
        check_slack_identities(roots)
        t = len(roots)
        weights = [
            [sp.Rational(1, t)] * t,
            [sp.Rational(1)] + [sp.Rational(0)] * (t-1),
            [sp.Rational(i+1, t*(t+1)//2) for i in range(t)],
        ]
        check_hankel(roots, g, weights)
        count += 1
    check_repeated_characteristic([0, 0, 1, 2], [0, 1, 2])
    check_repeated_characteristic([-1, -1, 2, 2], [-1, 2])
    check_repeated_characteristic([5, 5, 5], [5])
    check_degenerate_two_point()
    check_nonrational_hermitian_spectrum()
    check_order_three_determinant()
    print(f"PASS: {count} ordered spectra; slack, root, Hankel and Slater checks")
    print("PASS: repeated characteristic polynomials with t=3,2,1")
    print("PASS: rational-entry Hermitian matrix with nonrational spectrum")
    print("PASS: exact two-point/point LMI grid equivalence")
    print("PASS: order-three four-by-four determinant identity")


if __name__ == "__main__":
    main()
