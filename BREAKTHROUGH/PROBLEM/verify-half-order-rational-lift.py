"""Numerical/exact-rational audit of the half-order K-rational construction.
Run: python3 verify_half_order_lift.py
The LMI coefficient matrices are constructed over QQ.  Floating point is used
only for roots, SOS factors, and independent numerical audits.
"""
import numpy as np
import sympy as sp
from numpy.polynomial import Polynomial as P

T = sp.symbols('T')
x, y = sp.symbols('x y')

def companion_power_sums(f, nmax):
    f = sp.Poly(f, T).monic()
    n = f.degree(); cs = f.all_coeffs()  # descending
    # Companion with ones on the subdiagonal and -reversed lower coefficients last.
    C = sp.zeros(n)
    for i in range(1, n): C[i, i-1] = 1
    for i in range(n): C[i, n-1] = -cs[n-i]
    ps = [sp.Integer(n)]
    A = sp.eye(n)
    for m in range(1, nmax+1):
        A = A*C
        ps.append(sp.expand(A.trace()))
    return ps

def tau(poly, ps):
    poly = sp.Poly(sp.expand(poly), T)
    ans = 0
    for (k,), c in poly.terms():
        ans += c*ps[k]
    return sp.expand(ans)

def npoly(f):
    p = sp.Poly(f, T)
    return P([float(c) for c in p.all_coeffs()[::-1]])

def poly_from_roots(a):
    p = P([1.])
    for z in a: p = p*P([-z, 1.])
    return p

def edge_data(a, j):
    t = len(a)
    z = (j, j+1) if j < t-1 else (0, t-1)
    ids = [i for i in range(t) if i not in z]
    Ts = a[ids]
    pT = poly_from_roots(Ts)
    if j < t-1:
        q = P([-a[j], 1.])*P([-a[j+1], 1.])
    else:
        q = P([-a[0], 1.])*P([a[-1], -1.])
    return z, ids, Ts, pT, q

def interpolate_with_optional_leading(Ts, ys, degree, sigma):
    """Interpolate r values.  If sigma is nonzero, fix the leading coefficient."""
    r = len(Ts)
    free = degree if sigma != 0 else degree+1
    assert free == r, (degree, r, sigma)
    A = np.array([[float(z)**k for k in range(free)] for z in Ts])
    b = ys - (sigma*Ts**degree if sigma != 0 else 0.)
    cf = np.linalg.solve(A, b)
    if sigma != 0: cf = np.r_[cf, sigma]
    return P(cf)

def sos2(H):
    """Return real polynomials F,G with F^2+G^2=H (numerically)."""
    cf = H.coef
    roots = np.roots(cf[::-1])
    if np.any(np.abs(roots.imag) < 2e-7):
        raise AssertionError(('positive polynomial has a real root', roots))
    top = roots[roots.imag > 0]
    assert 2*len(top) == len(roots)
    Q = np.poly(top)*np.sqrt(cf[-1])
    F = P(Q.real[::-1]); G = P(Q.imag[::-1])
    return F, G

def audit(name, f, digits=7, sigma_even=1e-4, seed=1234):
    print('\n===', name, '===')
    f = sp.Poly(sp.expand(f), T).monic().as_expr()
    t = f and sp.Poly(f, T).degree()
    r = t-2; D = r//2; L = r-2-D; s = D+3
    assert s == t//2+2 and L >= 0
    print('t,r,D,L,order,aux =', (t,r,D,L,s,t-3))
    roots = np.roots(sp.Poly(f, T).all_coeffs())
    assert np.max(np.abs(roots.imag)) < 1e-8
    a = np.sort(roots.real)
    assert np.min(np.diff(a)) > 1e-7
    pn = npoly(f); h0 = np.abs(pn.deriv()(a))
    # A real polynomial h_* interpolating |f'|, followed by a rational
    # coefficient approximation.  This is exactly the existence step in the proof.
    V = np.array([[z**k for k in range(t)] for z in a])
    hstar = np.linalg.solve(V, h0)
    hc = [sp.Rational(str(round(float(c), digits))) for c in hstar]
    h = sum(c*T**k for k,c in enumerate(hc))
    print('h(T) =', h)
    hn = npoly(h); hv = hn(a)
    assert np.all(hv > 0)
    print('max relative weight error =', float(np.max(np.abs(hv-h0)/h0)))

    # Power sums and the K-polynomial basis of the common moment kernel.
    maxdeg = 3*t+12
    ps = companion_power_sums(f, maxdeg)
    rows = [[ps[l+k] for k in range(t)] for l in range(L+1)]
    Pb = sp.Matrix(rows).nullspace()
    assert len(Pb) == s
    gs = [sum(v[k, 0]*T**k for k in range(t)) for v in Pb]
    B = np.array([[float(g.subs(T, z)) for g in gs] for z in a])
    assert np.linalg.matrix_rank(B) == s

    # Edge interpolation and rank-two dual factors.
    max_Herr = max_Berr = max_Serr = max_SOSerr = 0.
    Ws = []; Us = []
    for i in range(t): Us.append(hv[i]*np.outer(B[i], B[i]))
    for j in range(t):
        z, ids, Ts, pT, q = edge_data(a, j)
        ys = q(Ts)*pT.deriv()(Ts)**2/hv[ids]
        H = interpolate_with_optional_leading(Ts, ys, 2*D,
                    sigma_even if r % 2 == 0 else 0.)
        F, G = sos2(H)
        max_Herr = max(max_Herr, float(np.max(np.abs(H(Ts)-ys))))
        grid = np.linspace(a[0]-2, a[-1]+2, 101)
        max_SOSerr = max(max_SOSerr, float(np.max(np.abs(F(grid)**2+G(grid)**2-H(grid)))))
        psi = []
        for R in (F, G):
            v = np.zeros(t)
            v[ids] = R(Ts)/pT.deriv()(Ts)
            psi.append(v)
        W = np.zeros((s, s))
        for v in psi:
            w, *_ = np.linalg.lstsq(B, v, rcond=None)
            max_Berr = max(max_Berr, float(np.max(np.abs(B@w-v))))
            W += np.outer(w, w)
        Ws.append(W)
        slack = np.array([np.sum(Us[i]*W) for i in range(t)])
        target = q(a)
        max_Serr = max(max_Serr, float(np.max(np.abs(slack-target))))
        assert np.linalg.eigvalsh(W)[0] > -1e-7
    print('max interpolation / SOS / basis / slack errors =',
          (max_Herr, max_SOSerr, max_Berr, max_Serr))

    # Construct the exact QQ pencil X=sum c_i U_i via power sums.
    us = sp.symbols('u0:'+str(t-3))
    G3 = sp.Matrix(3, 3, lambda i,j: ps[i+j])
    alpha = (sp.Matrix([[1, T, T**2]])*G3.inv()*sp.Matrix([1, x, y]))[0, 0]
    Nrows = [[ps[l+k] for k in range(t)] for l in range(3)]
    Nb = sp.Matrix(Nrows).nullspace()
    assert len(Nb) == t-3
    kappas = [sum(v[k, 0]*T**k for k in range(t)) for v in Nb]
    c = alpha + sum(us[i]*kappas[i] for i in range(t-3))
    X = sp.Matrix(s, s, lambda i,j: tau(c*h*gs[i]*gs[j], ps))
    assert all(coeff.is_rational for entry in X for coeff in sp.Poly(entry, x, y, *us).coeffs())

    # Independent numerical evaluation of the pencil at exact convex preimages.
    Knum = np.array([[float(k.subs(T, z)) for k in kappas] for z in a])
    Gnum = np.array(G3).astype(float)
    rng = np.random.default_rng(seed)
    min_eig = np.inf; max_Xerr = 0.; max_cerr = 0.
    betas = [np.ones(t)/t]
    betas += [rng.dirichlet(np.ones(t)) for _ in range(20)]
    for beta in betas:
        xx = float(beta@a); yy = float(beta@(a*a))
        av = np.array([[1., z, z*z] for z in a]) @ np.linalg.inv(Gnum) @ np.array([1., xx, yy])
        # av[i] is alpha(lambda_i), up to roundoff.
        uv, *_ = np.linalg.lstsq(Knum, beta-av, rcond=None)
        max_cerr = max(max_cerr, float(np.max(np.abs(av+Knum@uv-beta))))
        sub = {x: xx, y: yy}
        sub.update({us[i]: float(uv[i]) for i in range(t-3)})
        XX = np.array(X.subs(sub)).astype(float)
        target = sum((beta[i]*Us[i] for i in range(t)), np.zeros((s,s)))
        max_Xerr = max(max_Xerr, float(np.max(np.abs(XX-target))))
        min_eig = min(min_eig, float(np.linalg.eigvalsh((XX+XX.T)/2)[0]))
    print('Slater/random minimum eigenvalue =', min_eig)
    print('max convex-coordinate / pencil errors =', (max_cerr, max_Xerr))
    assert max_Herr < 2e-6 and max_SOSerr < 2e-5 and max_Berr < 2e-6
    assert max_Serr < 2e-5 and max_cerr < 2e-6 and max_Xerr < 2e-5
    assert min_eig > -2e-6
    print('PASS')

if __name__ == '__main__':
    # Seven nonrational real roots, L=1 and order 5 (M102 would give order 6).
    f7 = sp.expand((T**2-2)*(T**2-3)*(T**2-5)*(T-1))
    audit('seven-root nonsplit example', f7, digits=8)
    # Six roots: the even-r one-extra-degree branch, order 5.
    f6 = sp.expand((T**2-2)*(T**2-3)*(T**2-5))
    audit('six-root even-r example', f6, digits=8, sigma_even=1e-4)
