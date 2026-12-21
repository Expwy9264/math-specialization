#!/usr/bin/env python3
"""Exact checks for representation-orbit-no-go.md (no numerical SDP)."""
import itertools
import sympy as sp
from sympy.combinatorics import Permutation

x, y, z, c = sp.symbols("x y z c", nonzero=True)
T = sp.symbols("T")
A = sp.Matrix([
    [-1, 0, -3, 2],
    [0, 3, -2, -3],
    [-3, -2, -3, -4],
    [2, -3, -4, 2],
])
f = sp.expand(A.charpoly(T).as_expr())
expected_f = T**4 - T**3 - 53*T**2 + 54*T + 390
assert sp.expand(f - expected_f) == 0
pf = sp.Poly(f, T)
assert pf.is_irreducible and pf.degree() == 4
disc = sp.discriminant(f, T)
assert disc == 8111108952
assert not sp.integer_nthroot(int(disc), 2)[1]
G, _ = sp.polys.numberfields.galoisgroups.galois_group(f, T)
assert G.degree == 4 and G.order() == 24 and G.is_symmetric

# The displayed A is exactly 2-local: expand in the ten real symmetric
# two-qubit Pauli strings. Every listed string acts on at most two qubits.
I = sp.eye(2)
X = sp.Matrix([[0, 1], [1, 0]])
Y = sp.Matrix([[0, -sp.I], [sp.I, 0]])
Z = sp.diag(1, -1)
pauli = {"I": I, "X": X, "Y": Y, "Z": Z}
names, mats = [], []
for a, b in itertools.product("IXYZ", repeat=2):
    M = sp.kronecker_product(pauli[a], pauli[b])
    if all(v.is_real for v in M) and M.T == M:
        names.append(a + b)
        mats.append(M)
assert len(mats) == 10
B = sp.Matrix.hstack(*[sp.Matrix(M).reshape(16, 1) for M in mats])
v = sp.Matrix(A).reshape(16, 1)
coef = (B.T * B).inv() * B.T * v
assert B * coef == v
expected_coef = dict(zip(
    ["II", "IX", "IZ", "XI", "XX", "XZ", "YY", "ZI", "ZX", "ZZ"],
    [sp.Rational(1, 4), -2, -sp.Rational(9, 4), -3, 0, 0, -2,
     sp.Rational(3, 4), 2, sp.Rational(1, 4)],
))
assert dict(zip(names, coef)) == expected_coef

# Degree-four Hankel pencil from M3. The only auxiliary variable is u_3=z.
fcoef = [390, 54, -53, -1]  # f_0,...,f_3; f=T^4+sum f_i T^i

def hankel(u3):
    u = [sp.Integer(1), x, y, u3]
    for j in range(3):
        u.append(sp.expand(-sum(fcoef[i] * u[j+i] for i in range(4))))
    assert len(u) == 7
    return sp.Matrix(4, 4, lambda i, j: sp.expand(u[i+j]))

H = hankel(z)
Hc = hankel(z/c)
assert H[0, 3] == z and Hc[0, 3] == z/c
# Scaling one auxiliary coordinate is exactly substitution and is inverted
# by z -> c*z. No other change to the pencil or output occurs.
assert sp.simplify(Hc.subs(z, c*z) - H) == sp.zeros(4)
assert sp.simplify(Hc.subs(c, 1) - H) == sp.zeros(4)

# Every transposition flips the ordered Vandermonde product, while every
# even permutation fixes it. Hence its S_4-orbit has exactly two values.
a = sp.symbols("a1:5")
delta = sp.prod([a[j] - a[i] for i in range(4) for j in range(i+1, 4)])
for i, j in itertools.combinations(range(4), 2):
    rule = {a[i]: a[j], a[j]: a[i]}
    assert sp.expand(delta.subs(rule, simultaneous=True) + delta) == 0
for perm in itertools.permutations(range(4)):
    rule = {a[i]: a[perm[i]] for i in range(4)}
    image = sp.expand(delta.subs(rule, simultaneous=True))
    parity = Permutation(list(perm)).signature()
    assert sp.expand(image - parity*delta) == 0

print("verified: explicit A is 2-local, real symmetric, chi is irreducible")
print("chi(A) =", f)
print("Disc =", disc, "(non-square), Galois group = S4 (order 24)")
print("verified: (4,1) Hankel scaling H_c, inverse substitution, u_3/c entry")
print("verified: all 6 transpositions flip delta; all even permutations fix it")
print("Pauli expansion coefficients:", dict(zip(names, coef)))
