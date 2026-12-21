#!/usr/bin/env python3
"""Exact checks for rational-moment-fiber-no-go.md.

No floating point, numerical SDP, or finite-sample argument is used.
The asymptotic primitive-group proof is in the accompanying Markdown file.
"""
import itertools
import sympy as sp

T, X = sp.symbols("T X")

# P_r = P_{r-1}(T^2-2), and P_r(2X) = 2 T_{2^r}(X).
P = [T, T**2 - 2]
for r in range(2, 9):
    P.append(sp.expand(P[-1].subs(T, T**2 - 2)))
for r in range(1, 9):
    p = sp.Poly(P[r], T)
    assert p.degree() == 2**r
    assert p.LC() == 1
    assert all(c % 2 == 0 for c in p.all_coeffs()[1:])
    assert abs(p.eval(0)) == 2  # Eisenstein at 2: 4 does not divide the constant.
    cheb = sp.expand(2 * sp.chebyshevt(2**r, X))
    assert sp.expand(P[r].subs(T, 2*X) - cheb) == 0

# Exact dyadic fiber recursion.  If y is a root of P_{r-1}, then both
# +/-sqrt(y+2) are roots of P_r and h=x^2-2 sends the pair to y.
E = [[-sp.sqrt(2), sp.sqrt(2)]]
assert all(sp.expand(P[1].subs(T, x)) == 0 for x in E[0])
h = T**2 - 2
assert {sp.simplify(h.subs(T, x)) for x in E[0]} == {sp.Integer(0)}
for r in range(2, 5):
    previous = E[-1]
    current = [s * sp.sqrt(y + 2) for y in previous for s in (-1, 1)]
    for y in previous:
        for s in (-1, 1):
            x = s * sp.sqrt(y + 2)
            assert sp.simplify(h.subs(T, x) - y) == 0
            assert sp.simplify(P[r].subs(T, x) - P[r-1].subs(T, y)) == 0
    E.append(current)


def partitions(n):
    """All set partitions as canonical frozensets of frozensets."""
    out = []

    def extend(i, blocks):
        if i == n:
            out.append(frozenset(frozenset(b) for b in blocks))
            return
        for b in blocks:
            b.append(i)
            extend(i + 1, blocks)
            b.pop()
        blocks.append([i])
        extend(i + 1, blocks)
        blocks.pop()

    extend(1, [[0]])
    return out


def image_partition(partition, permutation):
    return frozenset(frozenset(permutation[i] for i in block)
                     for block in partition)


# Exhaustive small-t check: an S_t-invariant partition is only discrete or
# indiscrete.  The general proof uses 2-transitivity, not this computation.
for t in range(2, 7):
    perms = list(itertools.permutations(range(t)))
    for partition in partitions(t):
        invariant = all(image_partition(partition, sigma) == partition
                        for sigma in perms)
        assert invariant == (len(partition) in (1, t))

print("verified P_r recurrence, degrees, Eisenstein-at-2 conditions for r=1..8")
print("verified P_r(2X) = 2 T_(2^r)(X) for r=1..8")
print("verified exact two-to-one radical fibers through r=4")
print("verified all S_t-invariant set partitions exhaustively for t=2..6")
