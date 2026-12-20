"""Exact rational verification of the degree-three Hamming certificate.
No optimizer or floating-point arithmetic is used. PARI is used only for
exact rational determinants (Sylvester's positive-definiteness criterion).
"""
import itertools
import sympy as sp
from cypari2 import Pari
import hamming_cubic_certificate as cert

WEIGHTS = (1, 2, 3, 5, 7, 11, 13, 17)
POINTS = list(itertools.product((0, 1), repeat=8))
MONOMIALS = ([()] + list(itertools.chain.from_iterable(
    itertools.combinations(range(8), d) for d in range(1, 4))))
F = [((sum(WEIGHTS[i] * p[i] for i in range(8)) - 26)
      * (sum(WEIGHTS[i] * p[i] for i in range(8)) - 27)) for p in POINTS]
Z = [s for s in range(256) if F[s] == 0]
assert Z == cert.Z and len(Z) == 14

B = sp.Matrix([[int(all(p[i] for i in m)) if m else 1
                for m in MONOMIALS] for p in POINTS])
N = sp.Matrix(cert.N)
d = 79
G = sp.Matrix(d, d, lambda i, j: sp.Rational(cert.G[i][j]))
assert B.shape == (256, 93) and N.shape == (93, d)
assert B[Z, :] * N == sp.zeros(14, d)  # every basis factor vanishes at the roots
C = B * N

# c_s^T G c_s = f(s) at every one of the 256 Boolean points.
for s in range(256):
    row = C[s, :]
    value = sum(row[a] * C[s, b] * G[a, b]
                for a in range(d) for b in range(d))
    assert value == F[s], (s, value, F[s])
print('All 256 rational evaluation equations hold; 14-point kernel condition holds.')

# Every leading principal minor is strictly positive, hence G is positive definite.
pari = Pari()
minors = []
for k in range(1, d + 1):
    prefix = pari.matrix(k, k, [pari(str(G[i, j]))
                                for i in range(k) for j in range(k)])
    minors.append(pari.matdet(prefix))
assert all(delta > 0 for delta in minors)
print('All 79 leading principal minors are strictly positive (exact rational PARI).')
print('smallest leading minor =', min(minors))
print('certificate verified: f(C) is a sum of squares of cubic Boolean functions')
