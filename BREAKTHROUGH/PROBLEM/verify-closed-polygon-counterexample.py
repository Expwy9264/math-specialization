#!/usr/bin/env python3
"""Exact algebraic verification of the closed-polygon counterexample.

For t=4,5,6 this constructs M96's common two-square certificates, rewrites
all of them as closed planar polygons, and checks the original slack traces
and the right-inverse/kernel pencil. SymPy only; no SDP or floating point.
"""
import sympy as sp

x, y = sp.symbols('x y')
checks = 0


def alt_h(xs):
    n = len(xs)
    return sp.expand(sum((-1)**(n-i-1) * sp.prod(x-xs[k] for k in range(n) if k != i)
                         for i in range(n)))


def low_degree_two_squares(xs):
    """The cases n=2,3,4 suffice for the exact t=4,5,6 checks."""
    h = alt_h(xs)
    n = len(xs)
    if n == 2:
        return h, sp.sqrt(h), sp.Integer(0)
    assert n in (3, 4)
    P = sp.Poly(h, x)
    assert P.degree() == 2
    A, B, C = P.all_coeffs()
    f = sp.sqrt(A) * (x + B/(2*A))
    g = sp.sqrt(sp.simplify(C - B**2/(4*A)))
    assert sp.simplify(h - f**2 - g**2) == 0
    return h, f, g


def edge_q(a, e):
    if e < len(a)-1:
        return (x-a[e])*(x-a[e+1])
    return (x-a[0])*(a[-1]-x)


def vech(M):
    n = M.rows
    return sp.Matrix([M[i, j] for i in range(n) for j in range(i, n)])


def independent_columns(M):
    _, pivots = M.rref()
    return list(pivots)


def pencil_data(a, U):
    """Return basis matrices D, J and K for X=D*(J*z+K*u)."""
    t = len(a)
    UM = sp.Matrix.hstack(*[vech(u) for u in U])
    basis_idx = independent_columns(UM)
    D = [U[i] for i in basis_idx]
    b = len(D)
    moments = sp.Matrix.vstack(sp.Matrix([[1]*t]), sp.Matrix([list(a)]),
                               sp.Matrix([[z*z for z in a]]))
    L = moments[:, basis_idx]
    assert L.rank() == 3
    jcols = independent_columns(L)
    J0 = L[:, jcols].inv()
    J = sp.zeros(b, 3)
    for row, col in enumerate(jcols):
        J[col, :] = J0[row, :]
    assert sp.simplify(L*J - sp.eye(3)) == sp.zeros(3)
    K = L.nullspace()
    K = sp.Matrix.hstack(*K) if K else sp.zeros(b, 0)
    assert sp.simplify(L*K) == sp.zeros(3, K.cols)
    # Every original U_i occurs in the right-inverse/kernel fiber at its moment.
    DM = sp.Matrix.hstack(*[vech(d) for d in D])
    for i in range(t):
        ci = (DM.T*DM).inv()*DM.T*vech(U[i])
        z = moments[:, i]
        fib = J*z + K*(K.T*K).inv()*K.T*(ci-J*z)
        assert sp.simplify(ci-fib) == sp.zeros(b, 1)
    return D, J, K


def check_spectrum(int_nodes):
    global checks
    a = list(map(sp.Integer, int_nodes))
    t = len(a)
    n = t-2
    d = (n-1)//2
    L = n-2-d
    sdim = d+3
    assert sdim == (t+3)//2
    omega = sp.prod(x-z for z in a)
    domega = sp.diff(omega, x)
    h = [sp.Abs(domega.subs(x, z)) for z in a]
    eta = [(-1)**(t-i-1)/sp.sqrt(h[i]) for i in range(t)]

    # B has rows b(a_i)^T; its columns are a basis of M96's common V.
    constraints = sp.Matrix(L+1, t, lambda l, i: eta[i]*a[i]**l)
    basis_cols = constraints.nullspace()
    assert len(basis_cols) == sdim
    B = sp.Matrix.hstack(*basis_cols)
    assert B.rank() == sdim

    # U_i=h_i*C_i*C_i^T=b(a_i)b(a_i)^T, C_i=eta_i*b(a_i)^T.
    U = []
    C = sp.zeros(t, sdim)
    for i in range(t):
        u = B[i, :].T
        U.append(u*u.T)
        C[i, :] = eta[i]*B[i, :]
        assert sp.simplify(h[i]*C[i, :].T*C[i, :] - U[i]) == sp.zeros(sdim)
    assert sp.simplify(C.T*sp.ones(t, 1)) == sp.zeros(sdim, 1)
    checks += 3

    Ws = []
    for e in range(t):
        zero_indices = {e, e+1} if e < t-1 else {0, t-1}
        Tnodes = [z for i, z in enumerate(a) if i not in zero_indices]
        hT, fT, gT = low_degree_two_squares(Tnodes)
        pT = sp.prod(x-z for z in Tnodes)
        dpT = sp.diff(pT, x)
        q = edge_q(a, e)
        Fs = [[], []]
        for i, z in enumerate(a):
            qz = sp.expand(q.subs(x, z))
            if i in zero_indices:
                assert qz == 0
                Fs[0].append(sp.Integer(0)); Fs[1].append(sp.Integer(0))
            else:
                alpha = sp.sqrt(qz/hT.subs(x, z))
                Fs[0].append(alpha*fT.subs(x, z))
                Fs[1].append(alpha*gT.subs(x, z))
                assert sp.simplify(Fs[0][-1]**2+Fs[1][-1]**2-qz) == 0
                # M96 normalization, including the top-edge sign.
                eps = 1 if e < t-1 else -1
                assert sp.simplify(alpha*eta[i]-eps/dpT.subs(x, z)) == 0
                checks += 2
        coords = []
        for F in Fs:
            for ell in range(L+1):
                rel = sp.simplify(sum(eta[i]*a[i]**ell*F[i] for i in range(t)))
                assert rel == 0
                checks += 1
            coords.append((B.T*B).inv()*B.T*sp.Matrix(F))
        W = coords[0]*coords[0].T + coords[1]*coords[1].T
        Ws.append(W)

        # Closed planar vectors are A_e*C_i, where A_e has these two rows.
        M = C*W*C.T
        assert sp.simplify(M*sp.ones(t, 1)) == sp.zeros(t, 1)
        assert M.rank() <= 2
        for i in range(t):
            qz = sp.expand(q.subs(x, a[i]))
            assert sp.simplify(sp.trace(U[i]*W)-qz) == 0
            assert sp.simplify(M[i, i]-qz/h[i]) == 0
            vi = sp.Matrix([(coords[0].T*C[i, :].T)[0],
                            (coords[1].T*C[i, :].T)[0]])
            assert sp.simplify((vi.T*vi)[0]-qz/h[i]) == 0
            checks += 3
        vsum = sp.simplify(sum((sp.Matrix([(coords[0].T*C[i, :].T)[0],
                                           (coords[1].T*C[i, :].T)[0]])
                                for i in range(t)), sp.zeros(2, 1)))
        assert vsum == sp.zeros(2, 1)
        checks += 3

    D, J, K = pencil_data(a, U)
    assert K.cols <= min(t, sdim*(sdim+1)//2)-3
    # Uniform centroid is a Slater point: sum U_i=B^T B is positive definite.
    Gram = sp.simplify(B.T*B)
    _, diag = Gram.LDLdecomposition()
    assert all(v > 0 for v in diag.diagonal())
    checks += 2
    return t, sdim, K.cols


if __name__ == '__main__':
    results = []
    for nodes in [(-1, 0, 2, 5), (-2, 0, 1, 4, 6), (-2, -1, 1, 2, 5, 7)]:
        results.append(check_spectrum(nodes))
    print('PASS:', checks, 'exact algebraic checks')
    print('(t, closed-polygon order, auxiliary dimension) =', results)
    print('PASS: all original slack traces, diagonal identities, closed planar vectors,')
    print('      right-inverse/kernel fibers, and exact Slater LDL tests passed')
    print('For t=6: order 4 < t-1=5; all coefficients remain exact real algebraic numbers.')
