#!/usr/bin/env python3
"""Exact verification of the parabolic rank-one-expansion obstruction.

For every r>=2, t>=r+3 and integer spectrum 1,...,t, constructs an
order-(r+t) PSD slack factorization.  At vertex 2 the left factor is I_r.
The kernel of the edge map restricts on that I_r block to a space containing
r quadrics with no common nonzero real isotropic vector.

Run: python3 verify_rank_one_obstruction.py
Optional: python3 verify_rank_one_obstruction.py rmax t_extra
"""
import sys
from fractions import Fraction
import sympy as sp


def symmetric_basis_zero_trace(r):
    out = [sp.diag(*[1 if k == i else -1 if k == i+1 else 0
                       for k in range(r)]) for i in range(r-1)]
    H = sp.zeros(r)
    H[0, 1] = H[1, 0] = 1
    out.append(H)
    assert len(out) == r
    assert all(sp.trace(H) == 0 for H in out)
    return out


def make_data(r, t, padded=0):
    assert r >= 2 and t >= r + 3 and padded >= 0
    a = list(range(1, t+1))
    one = sp.ones(1, 1)[0]

    def edge(j):  # j=0,...,t-1; homogeneous coefficients (constant,x,y)
        if j < t-1:
            aa, bb = a[j], a[j+1]
            return sp.Matrix([aa*bb, -(aa+bb), 1])
        return sp.Matrix([-a[0]*a[-1], a[0]+a[-1], -1])

    def eval_edge(h, k):
        return (h.T * sp.Matrix([1, a[k], a[k]**2]))[0]

    h = [edge(j) for j in range(t)]
    S = sp.Matrix(t, t, lambda i, j: sp.Integer(eval_edge(h[j], i)))
    assert all(S[i, j] >= 0 for i in range(t) for j in range(t))
    # Exact zero pattern: two incident edges per vertex, positive otherwise.
    for i in range(t):
        incident = {0, t-1} if i == 0 else ({t-2, t-1} if i == t-1 else {i-1, i})
        assert sum(S[i, j] == 0 for j in range(t)) == 2
        assert all((S[i, j] == 0) == (j in incident) for j in range(t))

    # ell_k = alpha ell_1 + beta ell_2 + gamma ell_t for k=3,...,t-1,
    # here converted to zero-based indices k=2,...,t-2.
    basis = sp.Matrix.hstack(h[0], h[1], h[t-1])
    relations = {}
    for k in range(2, t-1):
        alpha, beta, gamma = basis.inv() * h[k]
        assert alpha*h[0] + beta*h[1] + gamma*h[t-1] == h[k]
        assert gamma == sp.Rational(S[1, k], S[1, t-1])
        assert gamma > 0
        relations[k] = (alpha, beta, gamma)

    c = sp.Rational(S[1, t-1], r)
    C = c * sp.eye(r)
    quad = symmetric_basis_zero_trace(r)
    H = {k: (quad[k-2] if 2 <= k <= r+1 else sp.zeros(r))
         for k in range(2, t-1)}
    nonzero_gammas = [relations[k][2] for k in range(2, r+2)]
    # Each selected H_k has spectral norm one; this rational epsilon
    # makes every B_k positive definite.
    epsilon = min(nonzero_gammas) * c / 2
    assert epsilon > 0
    B = {0: sp.zeros(r), 1: sp.zeros(r), t-1: C}
    for k in range(2, t-1):
        B[k] = relations[k][2]*C - epsilon*H[k]
        # Sylvester via exact Cholesky: a symbolic square root is allowed.
        assert sp.trace(B[k]) == S[1, k]
        assert B[k].cholesky() is not None
    assert all(sp.trace(B[j]) == S[1, j] for j in range(t))

    # U_i and W_j, optionally padded as U_i+ (i+1)I_p, W_j+0_p.
    U, W = [], []
    for i in range(t):
        Rblock = sp.eye(r) if i == 1 else sp.zeros(r)
        D = sp.zeros(t) if i == 1 else sp.diag(*list(S[i, :]))
        Ui = sp.diag(Rblock, D)
        if padded:
            Ui = sp.diag(Ui, (i+1)*sp.eye(padded))
        U.append(Ui)
    for j in range(t):
        E = sp.zeros(t); E[j, j] = 1
        Wj = sp.diag(B[j], E)
        if padded:
            Wj = sp.diag(Wj, sp.zeros(padded))
        W.append(Wj)
    assert all((U[i]*W[j]).shape == (r+t+padded, r+t+padded) for i in range(t) for j in range(t))
    for i in range(t):
        for j in range(t):
            assert sp.trace(U[i]*W[j]) == S[i, j], (r, t, padded, i, j)

    # The r kernel relations have I_r-block epsilon*H_k.  For padded data,
    # rank-one summands of U_2 can have a padding component, but no t-block;
    # pairing with these relations still sees only the original x vector.
    seen = []
    for k in range(2, t-1):
        alpha, beta, gamma = relations[k]
        K = gamma*W[t-1] - W[k]
        if alpha != 0:
            K += alpha*W[0]
        if beta != 0:
            K += beta*W[1]
        # M(K)=0 follows from the affine relation and is checked at all vertices.
        assert all(sp.trace(U[i]*K) == 0 for i in range(t))
        KR = K[:r, :r]
        assert sp.trace(KR) == 0
        seen.append(KR)
    # The selected r relations are exactly epsilon times the chosen quadrics.
    for idx, k in enumerate(range(2, r+2)):
        assert seen[k-2] == epsilon*quad[idx]
    # Independently check that these quadrics have only the zero real solution.
    x = sp.symbols('x0:%d' % r, real=True)
    eqs = [x[i]**2-x[i+1]**2 for i in range(r-1)] + [x[0]*x[1]]
    assert sp.solve(eqs, x, dict=True) == [{xi: 0 for xi in x}]
    return dict(r=r, t=t, order=r+t+padded, epsilon=epsilon, U=U, W=W, S=S)


def main():
    rmax = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    extra = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    for r in range(2, rmax+1):
        for t in range(r+3, r+4+extra):
            for p in (0, 3):
                d = make_data(r, t, p)
                print('PASS r=%d t=%d order=%d padded=%d eps=%s' %
                      (r, t, d['order'], p, d['epsilon']))
    print('All exact slack, PSD, kernel, and isotropy checks passed.')

if __name__ == '__main__':
    main()
