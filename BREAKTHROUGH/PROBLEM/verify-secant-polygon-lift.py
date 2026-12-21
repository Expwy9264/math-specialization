"""Exact rational construction for an S5 quintic, plus high-precision PSD checks.
Run: python3 verify_secant_polygon_lift.py
Requires sympy, numpy, mpmath (all standard in the project VM).
"""
import sympy as sp
import numpy as np
import mpmath as mp

T = sp.symbols('T')
x, y = sp.symbols('x y')
f = sp.Poly(T**5 - 10*T**3 - 5*T**2 + 10*T + 5, T)
h = sp.Poly(T**4 + 5*T**2 + 9*T + 11, T)
t = 5
r = t - 1
# Power sums are traces of powers of the rational companion matrix.
coeffs = f.all_coeffs()  # monic
C = sp.zeros(t)
for i in range(t-1):
    C[i, i+1] = 1
for j in range(t):
    C[t-1, j] = -coeffs[t-j]
p = [sp.Integer(0) for _ in range(41)]
Cp = sp.eye(t)
for k in range(len(p)):
    p[k] = sp.trace(Cp)
    Cp = sp.expand(Cp*C)

def poly(obj):
    return sp.Poly(sp.expand(obj), T)

def tau(obj):
    q = poly(obj)
    return sp.expand(sum(c*p[k] for (k,), c in q.terms()))

def centered(k):
    return T**k - p[k]/t

def entry(cpoly, k, ell):
    # k,ell=0,...,r-1 index centered powers T^(k+1)
    return sp.factor(tau(cpoly*h.as_expr()*centered(k+1)*centered(ell+1)))

# Particular affine solution of the first three moment equations.
G = sp.Matrix(3, 3, lambda a,b: p[a+b])
assert G.det() != 0
z = [sp.Integer(1), x, y]
alpha = [sum(G.inv()[a,b]*T**a for a in range(3)) for b in range(3)]
# Equivariant kernel of the same moment map.
M = sp.Matrix(3, t, lambda a,b: tau(T**(a+b)))
kappas = M.nullspace()
assert len(kappas) == t-3
kappas = [sp.Poly(sum(v[i]*T**i for i in range(t)), T) for v in kappas]
A = []
for a in range(3):
    A.append(sp.Matrix(r, r, lambda k,ell: entry(alpha[a], k, ell)))
Q = [sp.Matrix(r, r, lambda k,ell: entry(kap.as_expr(), k, ell)) for kap in kappas]
assert all(q.is_symmetric() for q in A+Q)
# Check the coefficient fields symbolically.
assert all(v.free_symbols == set() and sp.simplify(v).is_rational for q in A for v in q)
assert all(v.free_symbols == set() and sp.simplify(v).is_rational for q in Q for v in q)
Galois, alt = sp.galois_group(f, by_name=True)
assert Galois.name == 'S5' and alt is False
exact_roots = sp.real_roots(f)
assert len(exact_roots) == 5
# Exact real-algebraic certification of the open hypotheses (no floating point).
assert all(sp.sign(h.as_expr().subs(T, u)) > 0 for u in exact_roots)
exact_margins = []
for k in range(t):
    if k < t-1:
        q_exact = [(u-exact_roots[k])*(u-exact_roots[k+1]) for u in exact_roots]
    else:
        q_exact = [(u-exact_roots[0])*(exact_roots[-1]-u) for u in exact_roots]
    ell_exact = [sp.sqrt(q_exact[i]/h.as_expr().subs(T,exact_roots[i])) for i in range(t)]
    for i in range(t):
        if q_exact[i] == 0:
            continue
        margin = sum(ell_exact[j] for j in range(t) if j != i)-ell_exact[i]
        assert sp.sign(margin) > 0, (k,i)
        exact_margins.append(margin)
print('f =', f.as_expr())
print('h =', h.as_expr())
print('Galois group: S5; five distinct real roots')
print('EXACT: h positive at every root; all 15 strict polygon inequalities certified')
print('order = 4, auxiliary dimension = 2; all pencil entries are rational')
print('moment-kernel basis polynomials:')
for kap in kappas:
    print('  ', kap.as_expr())
print('pencil X = A0 + x*Ax + y*Ay + u1*Q1 + u2*Q2')
for name, q in zip(['A0','Ax','Ay','Q1','Q2'], A+Q):
    print(name, '=', q.tolist())

# High-precision numerical checks of the exact geometric hypotheses and slack factors.
mp.mp.dps = 80
roots = sorted(mp.re(v) for v in mp.polyroots(coeffs, maxsteps=1000))
hc = [mp.mpf(int(c)) for c in h.all_coeffs()]
def hv(u):
    return mp.polyval(hc, u)
weights = [hv(u) for u in roots]
assert min(weights) > 0
ps = [sum(u**k for u in roots)/t for k in range(2*r+1)]
psi = [np.array([float(u**(k+1)-ps[k+1]) for k in range(r)], dtype=float) for u in roots]
U = [float(weights[i])*np.outer(psi[i], psi[i]) for i in range(t)]

def lengths_for_edge(k):
    if k < t-1:
        q = [(u-roots[k])*(u-roots[k+1]) for u in roots]
    else:
        q = [(u-roots[0])*(roots[-1]-u) for u in roots]
    ell = [mp.sqrt(max(mp.mpf(0), q[i])/weights[i]) for i in range(t)]
    return q, ell

def closed_polygon(lengths):
    """Vectors with prescribed lengths and sum zero (longest <= sum others)."""
    lengths = [float(v) for v in lengths]
    order = sorted(range(len(lengths)), key=lambda i:lengths[i])
    a = [lengths[i] for i in order]
    n = len(a)
    out = [None]*n
    if n == 1:
        assert a[0] == 0
        out[0] = np.zeros(2)
    elif n == 2:
        assert abs(a[0]-a[1]) < 1e-12
        out[0] = np.array([a[0],0.]); out[1] = np.array([-a[1],0.])
    else:
        # Two longest sides close the chain formed by all other sides.
        A0 = sum(a[:-2]); Mside, Lside = a[-2], a[-1]
        assert A0+Lside-Mside >= -1e-10
        if A0 == 0:
            # Only two positive lengths, necessarily equal.
            assert abs(Lside-Mside) < 1e-10
            vecs = [np.array([Lside,0.]),np.array([-Mside,0.])]
        else:
            xx = (A0*A0+Lside*Lside-Mside*Mside)/(2*A0)
            yy2 = max(0.,Lside*Lside-xx*xx)
            pp = np.array([xx,float(mp.sqrt(yy2))])
            vecs = [np.array([A0,0.]), pp-np.array([A0,0.]), -pp]
        # vecs[0] is the chain of all but the last two lengths.
        out = [np.zeros(2) for _ in range(n)]
        # Preserve individual small vectors rather than their chain, for M=FF^T.
        cur = np.zeros(2)
        for i in range(n-2):
            out[i] = np.array([a[i],0.]); cur += out[i]
        pp = vecs[-1]*-1
        out[n-2] = pp-cur
        out[n-1] = -pp
    ans = [None]*len(lengths)
    for pos,idx in enumerate(order):
        ans[idx] = out[pos]
    assert max(np.linalg.norm(ans[i])-lengths[i] for i in range(n)) < 1e-7
    assert np.linalg.norm(sum(ans)) < 1e-7
    return ans

# C has rows psi_i. Its column space is 1-perp.
Cnum = np.array(psi)
left_inv = np.linalg.inv(Cnum.T@Cnum)@Cnum.T
W = []
min_margin = mp.inf
for k in range(t):
    q,ell = lengths_for_edge(k)
    min_margin = min(min_margin,sum(ell)-2*max(ell))
    vec = closed_polygon(ell)
    F = np.array(vec)
    Mm = F@F.T
    assert np.linalg.norm(Mm.sum(axis=1)) < 1e-6
    assert max(abs(Mm[i,i]-float(ell[i])**2) for i in range(t)) < 1e-7
    Wk = left_inv@Mm@left_inv.T
    W.append(Wk)
    err = max(abs(np.trace(U[i]@Wk)-float(q[i])) for i in range(t))
    assert err < 2e-5, (k,err)
    assert min(np.linalg.eigvalsh(Wk)) > -2e-7
print('minimum h(root) =', mp.nstr(min(weights),12))
print('minimum strict polygon margin =', mp.nstr(min_margin,12))
assert min_margin > mp.mpf('0.1')

# Convert exact pencil matrices to floats and verify all edge identities at random points.
Af = [np.array(q.tolist(),dtype=float) for q in A]
Qf = [np.array(q.tolist(),dtype=float) for q in Q]
# alpha_i(z) and kappa_i evaluations for coefficient conversion.
Ginv = np.array(G.inv().tolist(),dtype=float)
Knum = np.array([[float(kap.as_expr().subs(T,u)) for kap in kappas] for u in roots])
# P columns (1,lambda,lambda^2); alpha values from Ginv.
rng = np.random.default_rng(4)
max_edge_err = 0.0
for trial in range(20):
    xx,yy,u1,u2 = rng.normal(size=4)
    uv = [u1,u2]
    Xf = Af[0]+xx*Af[1]+yy*Af[2]+uv[0]*Qf[0]+uv[1]*Qf[1]
    for k in range(t):
        if k<t-1:
            line = yy-(roots[k]+roots[k+1])*xx+roots[k]*roots[k+1]
        else:
            line = (roots[0]+roots[-1])*xx-roots[0]*roots[-1]-yy
        err = abs(np.trace(Xf@W[k])-float(line))
        max_edge_err=max(max_edge_err,err)
assert max_edge_err < 2e-5, max_edge_err
print('maximum edge-identity error =',max_edge_err)
# Slater point at the centroid, zero auxiliary coordinates.
bcx=sum(roots)/t;bcy=sum(u*u for u in roots)/t
Xc=Af[0]+float(bcx)*Af[1]+float(bcy)*Af[2]
print('Slater eigenvalues =',np.linalg.eigvalsh(Xc))
assert min(np.linalg.eigvalsh(Xc)) > 0
# The same Slater matrix has rational entries: certify positivity by exact LDL.
# The centroid is x=p1/5=0, y=p2/5=20/5=4.
Xc_exact = A[0]+4*A[2]
_, diag_exact = Xc_exact.LDLdecomposition()
assert all(v > 0 for v in diag_exact.diagonal())
print('EXACT: rational Slater matrix certified positive definite by LDL')
# Every random convex combination is an explicit feasible preimage.
min_eig=float('inf')
for trial in range(100):
    beta=rng.dirichlet(np.ones(t)); xx=sum(beta[i]*roots[i] for i in range(t)); yy=sum(beta[i]*roots[i]**2 for i in range(t))
    alpha_num=[np.array([1.,float(u),float(u*u)])@Ginv@np.array([1.,float(xx),float(yy)]) for u in roots]
    alpha_num=np.array(alpha_num)
    uv=np.linalg.lstsq(Knum,beta-alpha_num,rcond=None)[0]
    Xf=Af[0]+float(xx)*Af[1]+float(yy)*Af[2]+uv[0]*Qf[0]+uv[1]*Qf[1]
    assert np.linalg.norm(Xf-Xf.T)<1e-8
    min_eig=min(min_eig,min(np.linalg.eigvalsh(Xf)))
print('minimum sampled convex-preimage eigenvalue =',min_eig)
assert min_eig > -2e-6
print('PASS: rational order-4 lifted pencil for an S5 quintic; slack and feasibility checks passed')
