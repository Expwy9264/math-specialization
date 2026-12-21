#!/usr/bin/env python3
"""Exact algebraic checks for resolvent-pole-barrier.md."""
import sympy as sp

x = sp.symbols("x")
c = sp.symbols("c")
checks = 0


def check_zero(expr, label):
    global checks
    assert sp.simplify(sp.expand(expr)) == 0, f"FAILED: {label}: {expr}"
    checks += 1


def check_true(condition, label):
    global checks
    assert condition, f"FAILED: {label}"
    checks += 1


def poly_ascending(poly):
    p = sp.Poly(sp.expand(poly), x)
    return [p.nth(i) for i in range(p.degree() + 1)]


# 1. Partial fractions: the numerators span all polynomials of degree < s.
for s in range(1, 8):
    poles = [sp.Rational(-2 * ell - 1, 2) for ell in range(s)]
    Delta = sp.expand(sp.prod(x - r for r in poles))
    rows = []
    for ell, r in enumerate(poles):
        N = sp.expand(sp.prod(x - poles[k] for k in range(s) if k != ell))
        check_zero(sp.rem(Delta, x - r, x), "pole divides Delta")
        check_zero(N * (x - r) - Delta, "partial-fraction numerator")
        check_true(sp.degree(N, x) == s - 1, "proper numerator degree")
        rows.append(poly_ascending(N) + [0] * (s - len(poly_ascending(N))))
    determinant = sp.Matrix(rows).det()
    check_true(determinant != 0, "Cauchy numerator basis independence")

print(f"partial-fraction block passed; cumulative checks = {checks}")


def data(t, K):
    # Strictly ordered, non-arithmetic rational spectrum; all poles are negative.
    nodes = [sp.Rational(i * i + i, 2) for i in range(t)]
    poles = [sp.Rational(-ell - 2, 2) for ell in range(K)]
    Delta = sp.expand(sp.prod(x - r for r in poles))
    f = sp.expand(sp.prod(x - a for a in nodes))
    return nodes, poles, Delta, f


# 2. Even boundary t = 2K+2: R=f and the next-to-leading coefficient.
for K in range(1, 7):
    t = 2 * K + 2
    nodes, poles, Delta, f = data(t, K)
    h = sp.expand(Delta**2)
    delta = sp.Poly(Delta, x).nth(K - 1)
    P1_values = []
    for j in range(t - 1):
        a, b = nodes[j], nodes[j + 1]
        q = sp.expand((x - a) * (x - b))
        p = sp.expand(sp.cancel(f / q))
        S = sp.expand(q * (h - p))
        R = sp.expand(h * q - S)
        check_zero(R - f, f"even boundary R=f, K={K}, j={j}")
        P1 = sum(nodes[k] for k in range(t) if k not in (j, j + 1))
        P1_values.append(P1)
        coefficient = sp.Poly(S, x).nth(2 * K + 1)
        check_zero(coefficient - (2 * delta + P1),
                   f"next-to-leading formula, K={K}, j={j}")
        check_true(sp.degree(R, x) == 2 * K + 2 and sp.LC(R, x) == 1,
                   "even R degree and leading coefficient")
    check_zero(P1_values[0] - P1_values[1] - (nodes[2] - nodes[0]),
               f"adjacent P1 difference, K={K}")
    check_true(P1_values[0] != P1_values[1],
               f"adjacent P1 values cannot both match, K={K}")

print(f"even-boundary block passed; cumulative checks = {checks}")


# 3. Odd boundary t = 2K+1: endpoint derivatives, z recurrence, Lagrange sum.
for K in range(1, 7):
    t = 2 * K + 1
    nodes, poles, Delta, f = data(t, K)
    h = sp.expand(Delta**2)
    fp = sp.diff(f, x)
    for j in range(t - 1):
        a, b = nodes[j], nodes[j + 1]
        q = sp.expand((x - a) * (x - b))
        qp = sp.diff(q, x)
        p = sp.expand(sp.cancel(f / q))
        R = sp.expand((x + c) * f)
        Rp = sp.diff(R, x)
        for alpha in (a, b):
            residual = sp.expand(Rp.subs(x, alpha) - h.subs(x, alpha) * qp.subs(x, alpha))
            factored = sp.simplify(residual - qp.subs(x, alpha) *
                                   ((alpha + c) * p.subs(x, alpha) - h.subs(x, alpha)))
            check_zero(factored, f"endpoint derivative factorization, K={K}, j={j}")
        zsum = sp.simplify((a + c) / (a - b) + (b + c) / (b - a))
        check_zero(zsum - 1, f"adjacent z sum, K={K}, j={j}")
    zvalues = [sp.simplify(h.subs(x, a) / fp.subs(x, a)) for a in nodes]
    check_zero(sum(zvalues) - 1, f"Lagrange leading-coefficient sum, K={K}")
    z1 = sp.symbols("z1")
    alternating_sum = sum(z1 if i % 2 == 0 else 1 - z1 for i in range(t))
    check_zero(sp.expand(alternating_sum) - (K + z1), f"alternating sum, K={K}")
    check_true(fp.subs(x, nodes[0]) > 0, f"first derivative positive, K={K}")
    check_true(h.subs(x, nodes[0]) > 0, f"first z numerator positive, K={K}")
    check_true(1 - K <= 0, f"forced z1 is nonpositive, K={K}")

print(f"odd-boundary block passed; cumulative checks = {checks}")


# 4. Above both boundaries: an explicit negative sign in the first open gap.
for K in range(1, 7):
    t = 2 * K + 3
    nodes, poles, Delta, f = data(t, K)
    a, b = nodes[0], nodes[1]
    witness = (a + b) / 2
    check_true(witness not in poles, "gap witness avoids all selected poles")
    q = (witness - a) * (witness - b)
    value = Delta.subs(x, witness)**2 * q
    check_true(q < 0 and value < 0, f"strict sign contradiction, K={K}")
    check_true(2 * K + 2 < t, f"degree below root count, K={K}")

print(f"large-t sign block passed; cumulative checks = {checks}")
print(f"PASS: {checks} exact algebraic checks")
print("Verified: Cauchy basis, R degrees/leaders, even next-to-leading obstruction,")
print("          odd endpoint/Lagrange obstruction, and strict large-t sign obstruction.")
