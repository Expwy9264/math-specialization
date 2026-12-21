#!/usr/bin/env python3
"""Exact checks for algebraic-norm-obstruction.md (SymPy, no numerical proof)."""
import sympy as sp

x, y = sp.symbols("x y")
checks = 0


def degx(p):
    p = sp.expand(p)
    return -10**9 if p == 0 else sp.degree(p, x)


def reduce_mod(F, m):
    # m is monic in y, so this remainder has polynomial x-coefficients.
    return sp.expand(sp.rem(sp.expand(F), m, y))


def multiplication_and_norm(F, m, delta):
    M = sp.zeros(delta)
    for j in range(delta):
        r = reduce_mod(F * y**j, m)
        for i in range(delta):
            M[i, j] = sp.expand(r.coeff(y, i))
    return M, sp.expand(M.det())


def mu_of(m, delta):
    return max([0] + [degx(m.coeff(y, h)) for h in range(delta)])


# 1. Norm and degree bound for several irreducible minimal polynomials.
cases = [
    y - (x + 1),
    y**2 - x,
    y**2 - (x**2 + 1),
    y**3 - x,
    y**3 - x - 1,
    y**2 + x*y - 2,
]
for m in cases:
    delta = sp.degree(m, y)
    mu = mu_of(m, delta)
    for d in (0, 1, 2):
        features = []
        for z in range(2):
            psi = 0
            for k in range(delta):
                A = sum(sp.Integer(z + k + j + 1) * x**j
                        for j in range(d + 1))
                psi += A * y**k
            features.append(psi)
        q = (x - 2) * (x - 3)
        F = sp.expand(features[0]**2 + features[1]**2 - q)
        M, norm = multiplication_and_norm(F, m, delta)
        D = max(2*d, 2) + (delta - 1)*mu
        bound = delta*(D + (delta - 1)*mu)
        assert norm != 0
        assert degx(norm) <= bound, (m, d, degx(norm), bound)
        # Check the matrix entries' separate degree bound used in the proof.
        entry_bound = D + (delta - 1)*mu
        assert all(degx(M[i, j]) <= entry_bound
                   for i in range(delta) for j in range(delta))
        checks += 2 + delta**2

# 2. Square-root norm formula and specialization at a zero on the real branch.
A = x - 6
B = sp.Integer(1)
F = A + B*y
m = y**2 - x
M, norm = multiplication_and_norm(F, m, 2)
assert M == sp.Matrix([[A, x*B], [B, A]])
assert norm == sp.expand(A**2 - x*B**2)
assert sp.factor(norm) == (x - 4)*(x - 9)
assert F.subs({x: 4, y: 2}) == 0
assert norm.subs(x, 4) == 0
checks += 5

# On (2,3), q<0; hence every tested SOS-minus-q is strictly positive there.
q = (x - 2)*(x - 3)
psi0 = 1 + y
psi1 = x + 2*y
F = sp.expand(psi0**2 + psi1**2 - q)
value_at_branch = sp.simplify(F.subs({x: sp.Rational(9, 4),
                                      y: sp.Rational(3, 2)}))
assert value_at_branch > 0
assert q.subs(x, sp.Rational(9, 4)) < 0
checks += 2

# 3. Pure-radical corollary, including varying radical degree and d.
for delta in range(1, 9):
    for d in range(6):
        for rho in range(6):
            N = delta*(d + 1)
            Delta = delta*(max(2*d, 2) + 2*(delta - 1)*rho)
            assert N >= 1
            assert Delta <= 2*(rho + 1)*N**2, (delta, d, rho, Delta, N)
            checks += 1

# 4. Explicit nine-point exclusion for W_{1,Y^2-x}.
delta, d, mu = 2, 1, 1
N = delta*(d + 1)
Delta = delta*(max(2*d, 2) + 2*(delta - 1)*mu)
assert N == 4 and Delta == 8
positive_spectrum = list(range(1, 10))
assert len(positive_spectrum) > Delta
checks += 3

print(f"PASS: {checks} exact algebraic/combinatorial checks")
print("Norm specialization: (x-6)^2-x=(x-4)(x-9); F(4,sqrt(4))=0")
print("Explicit environment: m=Y^2-x, d=1, ambient N=4, Delta=8")
print("Therefore no lower-edge SOS certificate on the 9 points 1,...,9")
print("from this ambient algebraic feature space.")
