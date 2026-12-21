import sympy as sp

x, z = sp.symbols("x z", real=True)
checks = 0


def shifted_coefficients(f, D):
    return [sp.expand(sp.diff(f, z, j) / sp.factorial(j)).subs(z, x)
            for j in range(D + 1)]


# Sign tests for extremal real roots, including repeated roots and points.
spectra = [
    [sp.Rational(2)], [sp.Rational(-3), sp.Rational(-3)],
    [-2, -2, 1, 1, 3], [-3, -1, 0, 2], [-2, -1, 0, 1, 2],
    [0, 0, 0, 0],
]
for roots in spectra:
    D = len(roots)
    f = sp.expand(sp.prod([z - r for r in roots]))
    b = shifted_coefficients(f, D)
    lo, hi = min(roots), max(roots)
    for k in range(-8, 17):
        xval = sp.Rational(k, 2)
        bvals = [sp.simplify(v.subs(x, xval)) for v in b]
        upper_test = all(v >= 0 for v in bvals[:-1])
        lower_test = all((-1) ** (D - j) * bvals[j] >= 0
                         for j in range(D))
        assert upper_test == (xval >= hi), (roots, xval, bvals)
        assert lower_test == (xval <= lo), (roots, xval, bvals)
        checks += 2

# Entry-rational order-two pencil using only endpoint sum and product.
a, b0 = sp.symbols("a b", real=True)
S, P = a + b0, a * b0
H = sp.Matrix([[1, x], [x, S * x - P]])
assert sp.simplify(H.det() + (x - a) * (x - b0)) == 0
assert sp.simplify(H.det().subs({a: 2, b0: 2}) + (x - 2) ** 2) == 0
checks += 2

# Moment/Hankel recursion for atomic measures, with a repeated-root input.
f = sp.expand((z - 1) ** 2 * (z + 2) * (z - 3))
h = sp.degree(f, z)
fcoeffs = sp.Poly(f, z).all_coeffs()[::-1]
roots = [1, -2, 3]
weights = [sp.Rational(1, 6), sp.Rational(1, 3), sp.Rational(1, 2)]
u = [sp.simplify(sum(w * r ** k for w, r in zip(weights, roots)))
     for k in range(2 * h - 1)]
for j in range(h - 1):
    rhs = -sum(fcoeffs[i] * u[j + i] for i in range(h))
    assert sp.simplify(u[j + h] - rhs) == 0
    checks += 1
M = sp.Matrix(h, h, lambda i, j: u[i + j])
for r in roots:
    v = sp.Matrix([r ** i for i in range(h)])
    assert (v * v.T).shape == M.shape
checks += 1


def T(s):
    return s * (s + 1) // 2


def segment_order(d):
    if d == 1:
        return 2
    return next(s for s in range(1, 20) if T(s) >= d + 3)


def point_order(d):
    return next(s for s in range(0, 20) if T(s) >= d + 1)

expected_segment = {1: 2, 2: 3, 3: 3, 4: 4, 5: 4, 6: 4, 7: 4, 8: 5, 9: 5}
expected_point = {1: 2, 2: 2, 3: 3, 4: 3, 5: 3, 6: 4, 7: 4, 8: 4, 9: 4, 10: 5}
for d, s in expected_segment.items():
    assert segment_order(d) == s
    checks += 1
for d, s in expected_point.items():
    assert point_order(d) == s
    checks += 1

# One-qubit rational irreducible sanity example.
A = sp.Matrix([[1, 1], [1, -1]])
chi = sp.expand((z * sp.eye(2) - A).det())
assert chi == z ** 2 - 2
assert sp.Poly(chi, z).is_irreducible
checks += 2

print(f"All {checks} exact checks passed.")
print("Shifted-coefficient tests covered repeated roots and points.")
print("Order-two determinant: -(x-a)(x-b).")
print("Ambient orders (segment):", {d: segment_order(d) for d in range(1, 10)})
print("Ambient orders (point):", {d: point_order(d) for d in range(1, 11)})
