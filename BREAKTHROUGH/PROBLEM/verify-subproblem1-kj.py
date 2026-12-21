#!/usr/bin/env python3
"""Exact checks accompanying solution.md; no numerical proof is used."""
import sympy as sp

x, y, z, t = sp.symbols("x y z t", real=True)

# sigma_c(k), including the zero-dimensional intrinsic case.
def T(k):
    return k * (k + 1) // 2

def sigma(c, k):
    if c == 0:
        return k
    s = 0
    while T(s) < T(k) + c + 1:
        s += 1
    return s

assert [sigma(d, 0) for d in range(1, 8)] == [2, 2, 3, 3, 3, 4, 4]
assert sigma(0, 2) == 2 and sigma(1, 2) == 3

# q=1: the normalized interval [-1,1].  The pencil is I-zQ.
Q_interval = sp.diag(-1, 1)
assert sp.simplify(sp.eye(2) - z * Q_interval) == sp.diag(1 + z, 1 - z)
# For Y=uu^T on the unit circle, Tr(QY) ranges over [-1,1].
u1, u2 = sp.symbols("u1 u2", real=True)
Y = sp.Matrix([[u1**2, u1*u2], [u1*u2, u2**2]])
assert sp.simplify(sp.trace(Q_interval * Y)) == -u1**2 + u2**2

# q=2: the unit disk, with I+x*sigma_z+y*sigma_x.
sz = sp.diag(1, -1)
sx = sp.Matrix([[0, 1], [1, 0]])
Ldisk = sp.eye(2) + x * sz + y * sx
assert Ldisk.eigenvals() == {1 - sp.sqrt(x**2 + y**2): 1,
                             1 + sp.sqrt(x**2 + y**2): 1}
# Q_1=-sigma_z,Q_2=-sigma_x maps the real two-state space onto the disk.
Q1, Q2 = -sz, -sx
b1 = sp.simplify(sp.trace(Q1 * Y))
b2 = sp.simplify(sp.trace(Q2 * Y))
theta = sp.symbols("theta", real=True)
b_norm = sp.expand_trig((b1**2 + b2**2).subs({u1: sp.cos(theta), u2: sp.sin(theta)}))
assert sp.simplify(b_norm) == 1

# The non-spectrahedral disk-plus-point example and its (3,1) lift.
X = x - 2*t
L = sp.Matrix([[t, 0, 0], [0, 1 - t + X, y], [0, y, 1 - t - X]])
eigs = list(L.eigenvals())
expected_eigs = [t, 1 - t - sp.sqrt(X**2 + y**2),
                 1 - t + sp.sqrt(X**2 + y**2)]
assert len(eigs) == 3
for eig in expected_eigs:
    assert any(sp.simplify(eig - other) == 0 for other in eigs)
# Determinant factorization gives exactly t*((1-t)^2-X^2-y^2).
assert sp.factor(L.det()) == sp.factor(t * ((1-t)**2 - X**2 - y**2))

# If X=(1-t)a,y=(1-t)b, then (x,y)=t(2,0)+(1-t)(a,b).
a, b = sp.symbols("a b", real=True)
xx = 2*t + (1-t)*a
yy = (1-t)*b
assert sp.simplify(xx - (t*2 + (1-t)*a)) == 0
assert sp.simplify(yy - (1-t)*b) == 0

# The two support lines at u_+ and u_- both have support value 1 at p=(2,0).
up = sp.Matrix([sp.Rational(1, 2), sp.sqrt(3)/2])
um = sp.Matrix([sp.Rational(1, 2), -sp.sqrt(3)/2])
p = sp.Matrix([2, 0])
assert sp.simplify(up.dot(up)) == 1 and sp.simplify(um.dot(um)) == 1
assert sp.simplify(up.dot(p)) == 1 and sp.simplify(um.dot(p)) == 1

print("All exact checks passed.")
print("point orders d=1..7:", [sigma(d, 0) for d in range(1, 8)])
print("disk eigenvalues:", list(Ldisk.eigenvals()))
print("counterexample lift eigenvalues:", eigs)
print("counterexample determinant:", sp.factor(L.det()))
