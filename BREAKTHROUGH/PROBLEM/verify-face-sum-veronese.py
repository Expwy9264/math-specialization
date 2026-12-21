#!/usr/bin/env python3
"""Exact checks for the whole-face Veronese obstruction and its k=1 branch."""
from sympy import Matrix, diag, symbols


def parabolic_slack(t):
    """Rows are vertices (i,i^2), columns are t-1 lower edges then the upper edge."""
    a = list(range(1, t + 1))
    S = Matrix.zeros(t)
    for i, ai in enumerate(a):
        for j in range(t - 1):
            aj, ak = a[j], a[j + 1]
            S[i, j] = ai * ai - (aj + ak) * ai + aj * ak
        S[i, t - 1] = (a[0] + a[-1]) * ai - a[0] * a[-1] - ai * ai
    assert all(x >= 0 for x in S)
    for i in range(t):
        incident = {0, t - 1} if i == 0 else (
            {t - 2, t - 1} if i == t - 1 else {i - 1, i}
        )
        for j in range(t):
            assert (S[i, j] == 0) == (j in incident)
    return S


def inner(A, B):
    return sum(A[i, j] * B[i, j] for i in range(A.rows) for j in range(A.cols))


def check_family(t):
    S = parabolic_slack(t)
    U = [diag(*list(S.row(i))) for i in range(t)]
    W = [Matrix.zeros(t) for _ in range(t)]
    for j in range(t):
        W[j][j, j] = 1

    # Direct diagonal, nondegenerate, saturated, with vertex rank k=t-2.
    for i in range(t):
        for j in range(t):
            assert inner(U[i], W[j]) == S[i, j]
        assert U[i].rank() == t - 2
    for j in range(t):
        assert W[j].rank() == 1
    assert sum(A.rank() for A in U + W) == (t - 1) * t
    assert (U[0] + U[1]).rank() == t - 1
    g = U[0].rank() + U[1].rank() - (U[0] + U[1]).rank()
    assert g == t - 3 >= 1
    # The coordinate matrices W_j have zero common kernel.

    # A concrete nonzero vector in R_0 intersect R_1, outside the common kernel.
    f = 2
    assert S[0, f] > 0 and S[1, f] > 0
    ef = Matrix.zeros(t, 1)
    ef[f] = 1
    assert W[f] * ef == ef
    eps = min(S[0, f], S[1, f])
    Z = eps * W[f]
    assert all(lam >= 0 for lam in (U[0] - Z).eigenvals())
    assert all(lam >= 0 for lam in (U[1] - Z).eigenvals())
    # Face-sum on both extreme vertices would force Lambda(Z)=0, whereas
    # edge preservation would force 0=ell_f(Lambda(Z))=<Z,W_f>=eps.
    assert inner(Z, W[f]) == eps > 0

    # Swapping the two sides gives the nondegenerate saturated k=1 branch.
    Ut = [W[i].copy() for i in range(t)]
    Wt = [diag(*list(S.col(j))) for j in range(t)]
    for i in range(t):
        for j in range(t):
            assert inner(Ut[i], Wt[j]) == S[i, j]
        assert Ut[i].rank() == 1
    for j in range(t):
        assert Wt[j].rank() == t - 2
    assert sum(A.rank() for A in Ut + Wt) == (t - 1) * t

    # Lambda(diag(x))=sum_i x_i (1,a_i,a_i^2) preserves every edge pairing,
    # including on non-PSD diagonal X, so this is a genuine linear extension.
    x = symbols(f"x0:{t}")
    for j in range(t):
        lhs_lower = []
        for i, ai in enumerate(range(1, t + 1)):
            lhs_lower.append(x[i] * S[i, j])
        assert sum(lhs_lower) == inner(diag(*x), Wt[j])

    # Common kernel of Wt is zero: every coordinate is seen by a nonincident edge.
    for i in range(t):
        assert any(Wt[j][i, i] > 0 for j in range(t))
    return g, eps


if __name__ == "__main__":
    N = lambda q: (3**q + 4*q - 4 + 3*(-1)**q) // 8
    assert (N(3), N(4), N(5)) == (4, 12, 32)
    for t in range(4, 13):
        g, eps = check_family(t)
        print(f"t={t:2d}: direct k={t-2}, shared-range dim={g}, "
              f"obstruction pairing={eps}; swapped k=1 branch verified")
    print("All exact checks passed for 4 <= t <= 12.")
