#!/usr/bin/env python3
"""Exact finite checks for the unsplit-domain formula in M81 §2.

Only the semialgebraic geometry is tested here.  The QE/Sampling degree
bounds, M8 compactification, and Galois argument are checked by reading.
"""

from fractions import Fraction
from itertools import combinations


def in_convex_hull(x, y, roots):
    """Decide membership using rational three-point barycentric coordinates."""
    for a, b, c in combinations(roots, 3):
        # No three points on y=x^2 are collinear, hence this determinant is nonzero.
        aa, bb, cc, dd = a - c, b - c, a * a - c * c, b * b - c * c
        det = aa * dd - bb * cc
        w = ((x - c) * dd - bb * (y - c * c)) / det
        u = (aa * (y - c * c) - (x - c) * cc) / det
        v = 1 - w - u
        if min(w, u, v) >= 0:
            return True
    return False


def in_formula(x, y, roots):
    """Evaluate exists a,b,p,q for all t R on the finite real root list."""
    roots = tuple(roots)
    for a in roots:
        for b in roots:
            if not (a <= x <= b and all(a <= t <= b for t in roots)):
                continue
            for p in roots:
                for q in roots:
                    if not (p <= x <= q and all(t <= p or t >= q for t in roots)):
                        continue
                    if y <= (a + b) * x - a * b and y >= (p + q) * x - p * q:
                        return True
    return False


root_sets = [
    (-2, 0, 3),
    (-4, -1, 2, 5),
    (-5, -2, 1, 4, 7),
    (0, 1, 10),
    (-7, -6, -1),
    tuple(range(-3, 5)),
]

checked = 0
for roots in root_sets:
    lo, hi = min(roots) - 1, max(roots) + 1
    xs = {Fraction(v, 2) for v in range(2 * lo, 2 * hi + 1)} | set(roots)
    ys = {Fraction(v, 2) for v in range(-2, 2 * max(r * r for r in roots) + 3)}
    ys |= {r * r for r in roots}
    ys |= {(a + b) * x - a * b for a, b, x in __import__("itertools").product(roots, roots, xs)}
    for x in xs:
        for y in ys:
            direct = in_convex_hull(x, y, roots)
            encoded = in_formula(x, y, roots)
            assert direct == encoded, (roots, x, y, direct, encoded)
            checked += 1

# The special root-section choice p=q=x must work, not merely nonroot cases.
for roots in root_sets:
    for x in roots:
        assert in_formula(x, x * x, roots)
        assert in_formula(x, (min(roots) + max(roots)) * x - min(roots) * max(roots), roots)

print(f"PASS: exact hull/formula agreement at {checked} points; root sections included")
