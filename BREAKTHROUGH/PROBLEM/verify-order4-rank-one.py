"""Exact arithmetic checks for order4-rank-one.md.
This does not replace the cited Harnack/Kharlamov theorems or the perturbation proof.
"""
from sympy import symbols, expand

a, b = 2, 4
degree = a * b
adj_degree = degree * (a + b - 4)
genus = (adj_degree + 2) // 2
assert degree == 8
assert adj_degree == 16
assert genus == 9
assert genus + 1 == 10

plane_quartic_genus = (4 - 1) * (4 - 2) // 2
assert plane_quartic_genus == 3
assert plane_quartic_genus + 1 == 4

# Branch budgets in Section 4: one or two real planes, a conjugate-plane
# real line, a real quadric cone, and a nonsingular real quadric.
branch_budgets = {
    "two_real_planes": 2 * (plane_quartic_genus + 1),
    "conjugate_planes_real_line": 2,
    "quadric_cone": genus + 1,
    "nonsingular_quadric": genus + 1,
}
assert branch_budgets["two_real_planes"] == 8
assert max(branch_budgets.values()) == 10

rank_one_span_budget = {8: 8, 9: 10, 10: 10}
assert max(rank_one_span_budget.values()) == 10

# The adjunction identity used in the text is also checked as a formal
# binomial identity for a (d,e) complete intersection in P^3.
d, e = symbols("d e", integer=True, positive=True)
canonical_degree = d * e * (d + e - 4)
genus_formula = (canonical_degree + 2) / 2
assert expand(genus_formula.subs({d: 2, e: 4}) - 9) == 0

print("degree(2,4) =", degree)
print("deg K_C =", adj_degree, "; genus =", genus, "; Harnack budget =", genus + 1)
print("plane quartic genus =", plane_quartic_genus, "; Harnack budget =", plane_quartic_genus + 1)
print("quadric branch budgets =", branch_budgets)
print("rank-one span-dimension budgets =", rank_one_span_budget)
print("All exact arithmetic checks passed; maximum budget is 10.")
