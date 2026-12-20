"""Exact certificate for one fixed n=8, r=4 slice obstruction only."""
import itertools
import numpy as np
import sympy as sp

n, r, degree = 8, 4, 2
vertices = list(itertools.combinations(range(n), r))
monomials = [S for k in range(degree + 1)
             for S in itertools.combinations(range(n), k)]
X = np.zeros((len(vertices), n), dtype=int)
for i, S in enumerate(vertices):
    X[i, list(S)] = 1
V = np.array([[int(np.prod(X[row, list(S)])) if S else 1
               for S in monomials] for row in range(len(vertices))], dtype=int)
j = X[:, 4:].sum(axis=1)
c = (-10, 17, 14, -1, 7)
M = sp.zeros(len(monomials))
for row in range(len(vertices)):
    M += int(c[j[row]]) * sp.Matrix(V[row]) * sp.Matrix(V[row]).T
q = (j - 1) * (j - 2)
q_pairing = sum(int(c[j[row]] * q[row]) for row in range(len(vertices)))
assert q_pairing == -10

z = sp.symbols('z')
f = z**3 - 3575*z**2 + 712920*z - 9237600
expected = (z**9 * (z-84)**4 * (z-72)**9
            * (z**2 - 628*z + 18120)**6 * f)
actual = M.charpoly(z).as_expr()
assert sp.expand(actual - expected) == 0
# The two quadratic roots are positive because 314^2 > 4*20119.
assert 314**2 - 4*20119 == 18120
# Three disjoint sign changes, and the degree is three, so all cubic roots are positive.
cubic_values = [f.subs(z, t) for t in (10, 15, 100, 1000, 3500)]
assert cubic_values[0] < 0 < cubic_values[1]
assert 0 < cubic_values[2] and cubic_values[3] < 0 < cubic_values[4]
print('PASS: exact certificate only for n=8, |x|=4, q=(j-1)(j-2), j=|x∩{4,5,6,7}|.')
print('dim monomial basis =', len(monomials), '; vertices =', len(vertices))
print('q pairing =', q_pairing)
print('charpoly =', sp.factor(actual))
print('cubic values at 10,15,100,1000,3500 =', cubic_values)
print('quadratic roots = 314 +/- 2*sqrt(20119), both positive.')
