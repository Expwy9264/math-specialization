"""Exact dual certificate for the cross-layer cubic SOS obstruction."""
import itertools
import sympy as sp

n, d = 6, 3
r = sp.Rational(5, 2)
monomials = [S for k in range(d + 1)
             for S in itertools.combinations(range(n), k)]
assert len(monomials) == 42

def falling(a, t):
    ans = sp.Integer(1)
    for i in range(t):
        ans *= a - i
    return ans

beta = [falling(r, t) / falling(n, t) for t in range(2 * d + 1)]
assert beta == [sp.Rational(1), sp.Rational(5, 12), sp.Rational(1, 8),
                sp.Rational(1, 64), -sp.Rational(1, 384),
                sp.Rational(1, 512), -sp.Rational(5, 1024)]

# If p = sum_S p_S x^S, then G(p^2) = p^T M p.
M = sp.Matrix([[beta[len(set(S).union(T))] for T in monomials]
               for S in monomials])
z = sp.symbols('z')
actual = M.charpoly(z).as_expr()
expected = (z**22 * (z - sp.Rational(105, 1024))**9
            * (z - sp.Rational(35, 1024))**5
            * (z - sp.Rational(7007, 3072))
            * (z - sp.Rational(1421, 3072))**5)
assert sp.expand(actual - expected) == 0
assert M.rank() == 20

# q(x) = (|x|-2)(|x|-3) = 6 - 4 sum_i x_i + 2 sum_{i<j} x_i x_j.
pairing = 6 - 4 * n * beta[1] + 2 * sp.binomial(n, 2) * beta[2]
assert pairing == -sp.Rational(1, 4)
assert pairing == (r - 2) * (r - 3)
assert M.trace() == (9 * sp.Rational(105, 1024)
                     + 5 * sp.Rational(35, 1024)
                     + sp.Rational(7007, 3072)
                     + 5 * sp.Rational(1421, 3072))

# The pulled-back spectral edge is genuinely nonnegative on the whole cube.
for x in itertools.product((0, 1), repeat=n):
    weight = sum(x)
    assert (weight - 2) * (weight - 3) >= 0

print('PASS: exact 42 x 42 cubic dual certificate.')
print('beta =', beta)
print('charpoly =', sp.factor(expected))
print('positive eigenvalue multiplicities: 105/1024 (9), 35/1024 (5),',
      '7007/3072 (1), 1421/3072 (5); zero multiplicity: 22')
print('G(q) =', pairing)
