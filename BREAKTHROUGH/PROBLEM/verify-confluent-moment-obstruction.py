#!/usr/bin/env python3
"""Exact checks for confluent-moment-obstruction.md.

SymPy is used only for algebraic identities; the general proof is in the note.
"""
import sympy as sp

X, eps = sp.symbols("X eps")
checks = 0


def check(condition, message):
    global checks
    if not condition:
        raise AssertionError(message)
    checks += 1


def confluent_functional(Q, nodes, multiplicities):
    """Coefficient of 1/X in the partial-fraction expansion of Q/p."""
    Q = sp.expand(Q)
    p = sp.prod((X - x) ** m for x, m in zip(nodes, multiplicities))
    total = 0
    for x, m in zip(nodes, multiplicities):
        pi = sp.cancel(p / (X - x) ** m)
        local = sp.cancel(Q / pi)
        term = sp.diff(local, X, m - 1).subs(X, x) / sp.factorial(m - 1)
        total += sp.cancel(term)
    return sp.cancel(total)


# 1. The confluent leading-coefficient identity, including repeated nodes.
families = [
    ([-2, 0, 3], [2, 1, 3]),
    ([0, 1], [2, 1]),
    ([-1, 2, 4], [1, 1, 1]),
    ([-2, -1, 1, 3], [2, 2, 1, 2]),
]
for nodes, multiplicities in families:
    M = sum(multiplicities)
    for degree in range(M):
        # A non-monic, non-sparse test polynomial of the stated degree.
        Q = X**degree + sum((j + 2) * X**j for j in range(degree))
        value = confluent_functional(Q, nodes, multiplicities)
        expected = sp.expand(Q).coeff(X, M - 1) if degree == M - 1 else 0
        check(sp.simplify(value - expected) == 0,
              f"confluent identity failed for {nodes}, {multiplicities}, degree {degree}")

# Check the same identity in the actual X^ell*R form used in the degree budget.
nodes, multiplicities = [0, 1, 3], [2, 1, 2]
M = sum(multiplicities)
for D in range(3):
    R = 2 * X**D - X + 5 if D else sp.Integer(7)
    for ell in range(M - 1 - D):
        check(confluent_functional(X**ell * R, nodes, multiplicities) == 0,
              "X^ell R degree-budget check failed")

# 2. Classification of all value-only confluent combinations Lambda_A(R).
def lagrange_values(R, nodes):
    result = 0
    for i, x in enumerate(nodes):
        basis = sp.prod((X - nodes[j]) / (x - nodes[j])
                        for j in range(len(nodes)) if j != i)
        result += R.subs(X, x) * basis
    return sp.expand(result)


def value_residual(A, R, nodes, multiplicities):
    # R and lagrange_values(R) have the same node values but different jets.
    return confluent_functional(A * (R - lagrange_values(R, nodes)),
                                nodes, multiplicities)


for nodes, multiplicities in families:
    M = sum(multiplicities)
    J = sp.prod((X - x) ** (m - 1) for x, m in zip(nodes, multiplicities))
    test_As = [X**a for a in range(M + 1)] + [sp.expand(J * (X + 2))]
    for A in test_As:
        divisible = sp.rem(A, J, X) == 0
        residual_is_zero = all(value_residual(A, X**d, nodes, multiplicities) == 0
                               for d in range(M + len(nodes) + 2))
        check(divisible == residual_is_zero,
              f"J-divisibility classification failed for A={A}")

# Critical example: A=X removes the derivative at the double node zero.
R = X**2 + 3 * X + 2
check(confluent_functional(X * R, [0, 1], [2, 1])
      == R.subs(X, 1) - R.subs(X, 0),
      "A=X should give a pure value relation")
check(value_residual(X, R, [0, 1], [2, 1]) == 0,
      "A=X should pass the value-residual test")
check(value_residual(1, R, [0, 1], [2, 1]) != 0,
      "A=1 should retain a genuine derivative term")

# 3. Explicit representative-dependence counterexample from the note.
f = X * (X - 1) * (X - 2)
Lambda = lambda Q: sp.cancel(Q.subs(X, 1) - Q.subs(X, 0) - sp.diff(Q, X).subs(X, 0))
check(Lambda(X**2 * (X - 1) / (X - 1)) == 1, "sanity check for Lambda")
for a, b in [(0, 0), (1, 0), (0, 1), (3, -2)]:
    check(Lambda(a + b * X) == 0, "linear confluent identity")
G = X**2 + f / 2
check(Lambda(G) == 0, "G must satisfy the confluent relation")
check(Lambda(X**2) == 1, "canonical representative must fail the relation")
for root in [0, 1, 2]:
    check(sp.expand(G - X**2).subs(X, root) == 0,
          "G and X^2 must have identical evaluations")

# A symmetric derivative trace is not invariant under adding f*u.
tau_jet = lambda g: sp.simplify(sum((g + sp.diff(g, X)).subs(X, root)
                                    for root in [0, 1, 2]))
check(tau_jet(f) == 3, "symmetric jet trace should detect f despite zero root values")
check(all(f.subs(X, root) == 0 for root in [0, 1, 2]), "f must vanish on E")

# 3. Open-interpolation degree and dimension formulas for both parities.
for t in range(5, 81):
    r = t - 2
    D = r // 2
    L = r - 2 - D
    dim = t - (L + 1)
    check(dim == D + 3 == t // 2 + 2,
          f"K-rational open-perturbation formula failed at t={t}")
    minimum_even_degree = r - 1 if r % 2 else r
    check(2 * D == minimum_even_degree,
          f"positive open-interpolation degree failed at t={t}")

    d = (r - 1) // 2
    L_real = r - 2 - d
    dim_real = t - (L_real + 1)
    check(dim_real == d + 3 == (t + 3) // 2,
          f"real base-point formula failed at t={t}")

# 4. Degeneration of M104's positive base interpolant under actual collisions.
def simple_h(nodes):
    r = len(nodes)
    return sp.expand(sum((-1) ** (r - i - 1)
                         * sp.prod(X - nodes[k] for k in range(r) if k != i)
                         for i in range(r)))

h2 = simple_h([0, eps])
check(h2 == eps and sp.limit(h2, eps, 0) == 0, "two-node collision")
h3 = simple_h([0, eps, 1])
check(sp.expand(h3 - (X**2 - 2 * eps * X + eps)) == 0, "three-node formula")
check(sp.limit(h3, eps, 0) == X**2, "three-node collision limit")
check(sp.simplify(sp.discriminant(h3, X) - 4 * eps * (eps - 1)) == 0,
      "three-node discriminant")
# For 0<eps<1 the leading coefficient is positive and the discriminant negative.

print(f"PASS: {checks} exact algebraic checks")
print("PASS: confluent identities, J-divisibility classification,")
print("      representative-dependence counterexample, both parity/dimension")
print("      formulas, and positive-base collision limits")
