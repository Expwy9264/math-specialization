#!/usr/bin/env python3
"""Exact algebraic checks for M95; the asymptotic proof is in the Markdown file."""
import sympy as s

u, v, d = s.symbols("u v d", positive=True)
a, b, c = s.symbols("a b c", real=True)
X = s.Matrix([
    [1-u, a, b, c],
    [a, u, d/2, -v/2],
    [b, d/2, v, 0],
    [c, -v/2, 0, d],
])
F = (1-u)*(u*v*d-d**3/4-v**3/4)
X0 = X.subs({a: 0, b: 0, c: 0})
assert s.factor(X0.det()-F) == 0
for q in (a, b, c):
    assert s.simplify(s.diff(X.det(), q).subs({a: 0, b: 0, c: 0})) == 0

Fu = s.diff(F, u)
Fv = s.diff(F, v)
assert s.simplify(Fv-(1-u)*(d*u-s.Rational(3, 4)*v**2)) == 0
assert s.simplify(Fu-(d*v-2*d*u*v+d**3/4+v**3/4)) == 0

# Derive, rather than assume, the two stationarity reductions.
d_on_stationary = 3*v**2/(4*u)
normalized = s.factor((Fu/(d*v)).subs(d, d_on_stationary))
expected = 1-s.Rational(5, 3)*u+9*v**3/(64*u**2)
assert s.simplify(normalized-expected) == 0
v_on_stationary = 2*s.sqrt(u*d/3)
G = s.powsimp(expected.subs(v, v_on_stationary), force=True)
expected_G = 1-s.Rational(5, 3)*u+s.sqrt(3)*d**s.Rational(3, 2)/(8*s.sqrt(u))
assert s.simplify(G-expected_G) == 0

# Squaring the nonzero radical term gives the polynomial relation (19).
elim = 64*u*(1-s.Rational(5, 3)*u)**2-3*d**3
assert s.simplify(64*u*(G-1+s.Rational(5, 3)*u)**2-3*d**3) == 0
assert s.solve(s.factor(elim.subs(d, 0)), u) == [s.Rational(3, 5)]
assert s.simplify(elim.subs({d: 0, u: s.Rational(1, 2)})-s.Rational(8, 9)) == 0
assert s.diff(expected_G, u) == -s.Rational(5, 3)-s.sqrt(3)*d**s.Rational(3, 2)/(16*u**s.Rational(3, 2))

# The determinant factor used in Sylvester's criterion after F_v=0.
bracket = u*v*d-d**3/4-v**3/4
assert s.simplify(bracket.subs(d, d_on_stationary)-(v**3/2-d_on_stationary**3/4)) == 0
face = u*(1-u)-a**2
assert s.solve([s.diff(face, u), s.diff(face, a)], [u, a], dict=True) == [{u: s.Rational(1, 2), a: 0}]

print("PASS: determinant and all five auxiliary stationarity directions")
print("PASS: Fu/(dv) = 1-5u/3+9v^3/(64u^2) after Fv=0")
print("PASS: G =", expected_G)
print("PASS: 64*u*(1-5*u/3)^2 = 3*d^3; limiting root u=3/5")
print("PASS: relative-face center u=1/2 has residual 8/9")
