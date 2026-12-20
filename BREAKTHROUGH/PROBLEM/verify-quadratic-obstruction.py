# Exact rational proof that (C-26)(C-27) has no degree-two SOS
# on the 70 weight-four subsets of [8], C=x1+2*x2+3*x3+5*x4
#                                      +7*x5+11*x6+13*x7+17*x8.
# No optimizer, floating-point data, or external file is used.
import itertools
import sympy as sp

D = 1_000_000
WEIGHTS = (1, 2, 3, 5, 7, 11, 13, 17)
NUMS = [-2124,
 -2944,
 2896,
 -780,
 14813,
 378,
 -395,
 499,
 18721,
 -550,
 10182,
 2885,
 60459,
 7817,
 7789,
 1379,
 2634,
 -674,
 29770,
 4760,
 3440,
 3501,
 587,
 9822,
 -68,
 -117,
 66185,
 8742,
 2881,
 164,
 190,
 9923,
 -4176,
 466,
 -3415,
 5774,
 -1050,
 10474,
 231762,
 -669,
 -4,
 4393,
 13324,
 -2438,
 87,
 926,
 237499,
 274,
 905,
 -1178,
 -1844,
 -1007,
 309,
 -1299,
 -802,
 239446,
 22529,
 -2676,
 173,
 -3782,
 267,
 -3716,
 -126,
 201,
 -255,
 -5505,
 505,
 -1655,
 1997,
 1521]
POINTS = list(itertools.combinations(range(8), 4))
assert len(POINTS) == len(NUMS) == 70
assert sum(NUMS) == D

# The unsigned point value of (C-26)(C-27).
C = [sum(WEIGHTS[i] for i in p) for p in POINTS]
F = sum(n * (c-26) * (c-27) for n, c in zip(NUMS, C))
assert F == -4832

# All monomials of degree at most two, then a basis of their
# evaluation space on the 70 points. The indices are exact data, not
# a numerical pivot choice.
MONOMIALS = ([()] + [(i,) for i in range(8)]
             + list(itertools.combinations(range(8), 2)))
COLS = [0,1,2,3,4,5,6,7,9,10,11,12,13,14,16,17,18,19,20,
        22,23,24,25,27,28,29,31,32]
def evaluation(p, m):
    if not m:
        return 1
    return sp.prod([int(i in p) for i in m])
V = sp.Matrix([[evaluation(p, m) for m in MONOMIALS] for p in POINTS])
B = V[:, COLS]
assert V.rank() == B.rank() == 28

# P = D * B^T diag(mu) B, where mu_S = NUMS[S]/D.
P = sp.zeros(28)
for n, p in zip(NUMS, POINTS):
    if n:
        b = B.row(POINTS.index(p))
        P += n * b.T * b

# An exact unit-lower-triangular LDL^T factorization with strictly
# positive rational pivots proves P positive definite. No leading
# principal minors or eigenvalues are tested approximately.
_, DIAGONAL = P.LDLdecomposition(hermitian=False)
assert all(d > 0 for d in DIAGONAL.diagonal())

print('Exact checks passed.')
print('sum of integer masses =', sum(NUMS), '; D =', D)
print('rank of degree-two evaluation space =', V.rank())
print('Lambda((C-26)(C-27)) =', sp.Rational(F, D), '=', F, '/', D)
print('all 28 rational LDL pivots are strictly positive')
