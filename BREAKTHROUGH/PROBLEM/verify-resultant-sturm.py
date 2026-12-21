#!/usr/bin/env python3
"""Exact checks for the chord-resultant/Sturm description of K_M^(2)."""
import random
import numpy as np
import sympy as sp

z, p, H = sp.symbols("z p H")


def chord_resultant(f, x):
    """Res_p^(D,D)(f(x-p), p^D f(x+H/p)), with formal degrees D,D."""
    f = sp.Poly(sp.expand(f), z)
    D = f.degree()
    F = sp.Poly(sp.expand(f.as_expr().subs(z, x - p)), p)
    G = sp.Poly(sp.expand(p**D * f.as_expr().subs(z, x + H / p)), p)
    # If G's degree drops, the formal resultant is LC(F)^(D-deg(G))
    # times the ordinary resultant.  This convention also covers f(x)=0.
    ordinary = sp.resultant(F.as_expr(), G.as_expr(), p)
    formal = F.LC() ** (D - G.degree()) * ordinary
    return sp.Poly(sp.expand(formal), H)


def variations(values):
    signs = [1 if v > 0 else -1 if v < 0 else 0 for v in values]
    signs = [s for s in signs if s]
    return sum(a * b < 0 for a, b in zip(signs, signs[1:]))


def sturm_counters(R):
    squarefree = sp.cancel(R.as_expr() / sp.gcd(R.as_expr(), sp.diff(R.as_expr(), H)))
    sequence = [sp.Poly(q, H) for q in sp.sturm(squarefree, H)]
    v_infinity = variations([q.LC() for q in sequence])

    def V(c):
        return variations([q.as_expr().subs(H, c) for q in sequence])

    return V, v_infinity


def resultant_sturm_member(f, x, y):
    """Evaluate formula (5) exactly; no eigenvalue computation is used."""
    h = sp.expand(y - x**2)
    R = chord_resultant(f, x)
    assert R.as_expr() != 0
    V, v_inf = sturm_counters(R)
    v0, vh = V(0), V(h)
    has_positive = v0 - v_inf > 0
    upper = R.as_expr().subs(H, h) == 0 or vh - v_inf > 0
    lower = v0 - vh > 0
    at_spectrum = sp.expand(f.subs(z, x)) == 0
    answer = h >= 0 and (
        (not has_positive and at_spectrum and h == 0)
        or (
            has_positive
            and upper
            and (at_spectrum or (h > 0 and lower))
        )
    )
    return bool(answer)


def pair_slice_member(distinct_roots, x, y):
    """Independent oracle: min/max of (x-u)(v-x), u<=x<=v."""
    roots = sorted(set(distinct_roots))
    h = sp.expand(y - x**2)
    heights = [
        (x - u) * (v - x)
        for u in roots if u <= x
        for v in roots if v >= x
    ]
    return bool(heights) and h >= min(heights) and h <= max(heights)


def check_spectrum(roots_with_multiplicity, xs, hs_extra=()):
    f = sp.expand(sp.prod(z - a for a in roots_with_multiplicity))
    count = 0
    for x in xs:
        heights = {
            (x - u) * (v - x)
            for u in set(roots_with_multiplicity) if u <= x
            for v in set(roots_with_multiplicity) if v >= x
        }
        hs = {sp.Rational(0), sp.Rational(1, 7), sp.Rational(1), sp.Rational(5)}
        hs.update(hs_extra)
        for h0 in heights:
            hs.update((h0, max(sp.Rational(0), h0 - sp.Rational(1, 100)),
                       h0 + sp.Rational(1, 100)))
        for h in hs:
            y = sp.expand(x**2 + h)
            got = resultant_sturm_member(f, x, y)
            expected = pair_slice_member(roots_with_multiplicity, x, y)
            assert got == expected, (roots_with_multiplicity, x, y, got, expected)
            count += 1
    return count


def exact_tests():
    random.seed(8)
    total = 0
    spectra = [[0], [0, 2], [-1, 0, 2], [0, 1, 2], [-2, -1, 0, 1, 3]]
    for D in range(1, 6):
        spectra.append(sorted(random.sample(range(-7, 8), D)))
    for roots in spectra:
        xs = {sp.Rational(-9), sp.Rational(9), sp.Rational(1, 3)}
        xs.update(sp.Rational(a) for a in roots)
        xs.update(sp.Rational(a + b, 2) for a, b in zip(roots, roots[1:]))
        total += check_spectrum(roots, sorted(xs))
    for roots in [[0, 0, 0], [-2, -2, 1, 1, 1], [-3, -1, -1, 2, 2, 4]]:
        xs = set(map(sp.Rational, roots)).union(
            {sp.Rational(-4), sp.Rational(1, 2), sp.Rational(5)})
        total += check_spectrum(roots, sorted(xs))

    # The displayed repeated-root/vertex example in the proof (formal resultant).
    f = sp.expand(z * (z - 1) * (z - 2))
    assert sp.expand(chord_resultant(f, 1).as_expr() + H**5 * (H**2 - 1)**2) == 0
    return total


def hermitian_matrix_tests():
    matrices = [
        sp.Matrix([[1, 2, 0], [2, -1, 1], [0, 1, 3]]),
        sp.Matrix([[1, 1 + 2*sp.I, 0], [1 - 2*sp.I, -2, sp.I], [0, -sp.I, 2]]),
        sp.Matrix([[2, 0, 0], [0, 2, 0], [0, 0, -1]]),
    ]
    total = 0
    for A in matrices:
        assert A == A.H
        f = sp.expand((z * sp.eye(A.rows) - A).det())
        for coefficient in sp.Poly(f, z).all_coeffs():
            assert sp.simplify(sp.im(coefficient)) == 0
        real_x = sp.Symbol("real_x", real=True)
        assert sp.simplify(sp.im(sp.expand(f.subs(z, real_x)))) == 0
        eigenvalues = np.linalg.eigvalsh(np.asarray(A, dtype=complex))
        for x in map(sp.Rational, [-4, -1, 0, sp.Rational(1, 2), 2, 4]):
            for h in map(sp.Rational, [0, sp.Rational(1, 3), 1, 3, 8]):
                y = x**2 + h
                got = resultant_sturm_member(f, x, y)
                xf, hf = float(x), float(h)
                heights = [(xf - u) * (v - xf) for u in eigenvalues if u <= xf + 1e-9
                           for v in eigenvalues if v >= xf - 1e-9]
                expected = bool(heights) and min(heights) - 1e-8 <= hf <= max(heights) + 1e-8
                assert got == expected, (A, x, y, got, expected, eigenvalues)
                total += 1
    return total


if __name__ == "__main__":
    exact_count = exact_tests()
    matrix_count = hermitian_matrix_tests()
    print(f"PASS exact spectrum/repeated-root/boundary checks: {exact_count}")
    print(f"PASS non-diagonal real/complex Hermitian checks: {matrix_count}")
    print("PASS formal (D,D) Sylvester convention and displayed vertex example")
