#!/usr/bin/env python3
"""Exact checks for lagrange-common-kernel.md (SymPy, no SDP/numerics)."""
import sympy as s

x = s.symbols('x')
checks = 0

def alt_h(xs):
    r = len(xs)
    return s.expand(sum((-1)**(r-i-1) * s.prod(x-xs[k] for k in range(r) if k != i)
                        for i in range(r)))

def poly_sos_low_degree(xs):
    """For r=2,3,4, h has degree 0 or 2; return an exact two-square decomposition."""
    h = alt_h(xs)
    r = len(xs)
    assert r in (2, 3, 4)
    if r == 2:
        return h, s.sqrt(h), s.Integer(0)
    P = s.Poly(h, x)
    assert P.degree() == 2
    A, B, C = P.all_coeffs()
    f = s.sqrt(A) * (x + B/(2*A))
    g = s.sqrt(s.simplify(C - B**2/(4*A)))
    return h, f, g

def edge_q(a, j):
    if j < len(a)-1:
        return (x-a[j])*(x-a[j+1])
    return (x-a[0])*(a[-1]-x)

# 1. Node values, degree, leading coefficient, and exact real-root isolation.
node_sets = [
    [0, 1], [-2, 3], [0, 1, 2], [-2, 0, 5],
    [0, 1, 2, 3], [-2, -1, 2, 5],
    [0, 1, 3, 4, 8], [-3, -1, 0, 2, 7],
    [0, 1, 2, 5, 6, 9], [-3, -1, 1, 2, 4, 8],
    [0, 2, 3, 5, 6, 8, 10],
]
for xs in node_sets:
    xs = list(map(s.Integer, xs))
    r = len(xs)
    p = s.prod(x-z for z in xs)
    h = alt_h(xs)
    assert h == s.expand(sum((-1)**(r-i-1)*p/(x-xs[i]) for i in range(r)))
    for z in xs:
        assert s.simplify(h.subs(x, z) - s.Abs(s.diff(p, x).subs(x, z))) == 0
        checks += 1
    d = (r-1)//2
    assert s.Poly(h, x).degree() == 2*d
    assert s.LC(h, x) > 0
    if s.Poly(h, x).degree() > 0:
        assert len(s.real_roots(h)) == 0
    else:
        assert h > 0
    checks += 4

# 2. Exact low-degree SOS identities and the Lagrange moment identities.
for xs in [[-1, 2], [0, 2, 5], [-2, 0, 1, 4], [0, 1, 3, 6]]:
    xs = list(map(s.Integer, xs))
    h, f, g = poly_sos_low_degree(xs)
    assert s.simplify(s.expand(h-f**2-g**2)) == 0
    assert max(s.Poly(f, x).degree(), s.Poly(g, x).degree() if g else 0) <= (len(xs)-1)//2
    p = s.prod(x-z for z in xs)
    dp = s.diff(p, x)
    r = len(xs)
    for k in range(r):
        moment = s.simplify(sum(z**k/dp.subs(x, z) for z in xs))
        assert moment == (0 if k <= r-2 else 1)
        checks += 1
    checks += 2

# 3. Full edge certificates, including the top edge and all common relations.
for aa in [[-1, 0, 2, 5], [-2, 0, 1, 4, 6], [-2, -1, 1, 2, 5, 7]]:
    aa = list(map(s.Integer, aa))
    t = len(aa)
    r = t-2
    d = (r-1)//2
    L = r-2-d
    omega = s.prod(x-z for z in aa)
    domega = s.diff(omega, x)
    eta = [(-1)**(t-i-1)/s.sqrt(s.Abs(domega.subs(x, aa[i]))) for i in range(t)]
    assert d+3 == (t+3)//2
    for j in range(t):
        zero_indices = {j, j+1} if j < t-1 else {0, t-1}
        T = [z for i, z in enumerate(aa) if i not in zero_indices]
        h, f, g = poly_sos_low_degree(T)
        pT = s.prod(x-z for z in T)
        dpT = s.diff(pT, x)
        q = edge_q(aa, j)
        eps = 1 if j < t-1 else -1
        Fs = [[], []]
        for i, z in enumerate(aa):
            qz = s.expand(q.subs(x, z))
            if i in zero_indices:
                assert qz == 0
                Fs[0].append(s.Integer(0)); Fs[1].append(s.Integer(0))
            else:
                hz = h.subs(x, z)
                alpha = s.sqrt(qz/hz)
                # Check the normalization identity alpha*eta = eps/p_T'.
                etaz = eta[i]
                assert s.simplify(alpha*etaz - eps/dpT.subs(x, z)) == 0
                Fs[0].append(alpha*f.subs(x, z))
                Fs[1].append(alpha*g.subs(x, z))
                assert s.simplify(Fs[0][-1]**2+Fs[1][-1]**2-qz) == 0
                checks += 2
        for F in Fs:
            for ell in range(L+1):
                relation = sum(eta[i]*aa[i]**ell*F[i] for i in range(t))
                assert s.simplify(relation) == 0
                checks += 1

print(f"PASS: {checks} exact algebraic checks")
print("PASS: h has positive leading coefficient and no real roots on all tested node sets")
print("PASS: every lower/top edge certificate for t=4,5,6 satisfies the common kernel")
print("dimensions:", {t: (t+3)//2 for t in range(4, 13)})
