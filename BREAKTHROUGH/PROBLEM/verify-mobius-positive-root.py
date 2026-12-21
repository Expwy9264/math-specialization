#!/usr/bin/env python3
"""Exact checks for mobius-positive-root.md (SymPy, no floating point)."""
import sympy as sp


def positive_root(a):
    a = [sp.nsimplify(x) for x in a]
    t = len(a)
    L = sp.zeros(t)
    for j in range(t - 1):
        for i in range(t):
            L[i, j] = sp.sqrt((a[i] - a[j]) * (a[i] - a[j + 1]))
    for i in range(t):
        L[i, t - 1] = sp.sqrt((a[i] - a[0]) * (a[-1] - a[i]))
    return L


def check_involution_scaling(a, alpha, beta):
    """Check RLC=D1 L D2 for tau(x)=(alpha*x+beta)/(x-alpha)."""
    a = [sp.nsimplify(x) for x in a]
    alpha, beta = sp.nsimplify(alpha), sp.nsimplify(beta)
    t = len(a)
    assert t % 2 == 0
    tau = lambda x: sp.simplify((alpha * x + beta) / (x - alpha))
    assert all(sp.simplify(tau(tau(x)) - x) == 0 for x in a)
    assert [sp.simplify(tau(a[i])) for i in range(t)] == list(reversed(a))
    L = positive_root(a)
    rho = [t - 1 - i for i in range(t)]
    sigma = [t - 2 - j for j in range(t - 1)] + [t - 1]
    R = sp.zeros(t)
    C = sp.zeros(t)
    for i in range(t):
        R[i, rho[i]] = 1
    for j in range(t):
        C[sigma[j], j] = 1
    delta = -alpha**2 - beta
    kappa = [x - alpha for x in a]
    r = [1 / abs(k) for k in kappa]
    c = []
    for j in range(t - 1):
        c.append(abs(delta) / sp.sqrt(abs(kappa[j] * kappa[j + 1])))
    c.append(abs(delta) / sp.sqrt(abs(kappa[0] * kappa[-1])))
    for i in range(t):
        for j in range(t):
            residual = sp.simplify(L[rho[i], sigma[j]] - r[i] * c[j] * L[i, j])
            assert residual == 0, (i, j, residual)
    D1, D2 = sp.diag(*r), sp.diag(*c)
    assert sp.simplify(R * L * C - D1 * L * D2) == sp.zeros(t)
    assert sp.simplify(R.det() * C.det()) == -1
    # This proves singularity without a costly radical determinant expansion.
    assert sp.simplify(D1.det() * D2.det()) != 0
    return L, R, C, D1, D2


def full_four_point_check():
    x, y = sp.symbols("x y", real=True)
    a = list(map(sp.Rational, [0, 2, 3, 7]))
    t = 4
    alpha = sp.Rational(a[0] * a[3] - a[1] * a[2], a[0] + a[3] - a[1] - a[2])
    beta = a[0] * a[3] - alpha * (a[0] + a[3])
    nondegenerate = ((a[0] - a[1]) * (a[0] - a[2]) *
                     (a[1] - a[3]) * (a[2] - a[3]) /
                     (a[0] + a[3] - a[1] - a[2])**2)
    assert sp.simplify(alpha**2 + beta - nondegenerate) == 0
    assert nondegenerate > 0
    L, _, _, _, _ = check_involution_scaling(a, alpha, beta)
    assert sp.simplify(L.det()) == 0
    assert L.rank() == 3

    # Exact full-column-rank factorization L=U V^T, with U=C and V=B^T.
    columns = L.columnspace()
    C = sp.Matrix.hstack(*columns)
    r = C.shape[1]
    assert r == 3 and C.rank() == r
    B = C.LUsolve(L)
    assert sp.simplify(C * B - L) == sp.zeros(t)
    V = B.T
    assert V.rank() == r
    X = [(C[i, :].T * C[i, :]) for i in range(t)]
    W = [(V[j, :].T * V[j, :]) for j in range(t)]
    M = L.applyfunc(lambda z: sp.simplify(z**2))
    for i in range(t):
        for j in range(t):
            assert sp.simplify(sp.trace(X[i] * W[j]) - M[i, j]) == 0
    assert all(mat.rank() == 1 for mat in X + W)

    # Moment-weight pencil: sum_i c_i (1,a_i,a_i^2)=(1,x,y).
    moments = sp.Matrix([[1] * t, a, [z**2 for z in a]])
    first = moments[:, :3]
    particular = sp.Matrix.vstack(first.inv() * sp.Matrix([1, x, y]), sp.zeros(t - 3, 1))
    kernel_vectors = moments.nullspace()
    assert len(kernel_vectors) == t - 3
    K = sp.Matrix.hstack(*kernel_vectors)
    u = sp.symbols("u0:" + str(t - 3), real=True)
    c = particular + K * sp.Matrix(u)
    assert sp.simplify(moments * c - sp.Matrix([1, x, y])) == sp.zeros(3, 1)
    pencil = sum((c[i] * X[i] for i in range(t)), sp.zeros(r))

    # All lower and upper edge pairings, including their exact affine forms.
    for j in range(t - 1):
        got = sp.expand(sum(c[i] * M[i, j] for i in range(t)))
        expected = a[j] * a[j + 1] - (a[j] + a[j + 1]) * x + y
        assert sp.simplify(got - expected) == 0
    got = sp.expand(sum(c[i] * M[i, t - 1] for i in range(t)))
    expected = -a[0] * a[-1] + (a[0] + a[-1]) * x - y
    assert sp.simplify(got - expected) == 0

    # Recover two nonnegative moment fibers exactly, not merely interior points.
    betas = [sp.Matrix([sp.Rational(1, 2)] + [sp.Rational(1, 6)] * 3),
             sp.Matrix([sp.Rational(1, 4)] * 4)]
    for beta_vec in betas:
        xy = moments * beta_vec
        alpha_at_xy = particular.subs({x: xy[1], y: xy[2]})
        sol = K.LUsolve(beta_vec - alpha_at_xy)
        c_at_xy = alpha_at_xy + K * sol
        assert sp.simplify(c_at_xy - beta_vec) == sp.zeros(t, 1)
        lifted = sum((beta_vec[i] * X[i] for i in range(t)), sp.zeros(r))
        pencil_at_xy = sp.simplify(pencil.subs({x: xy[1], y: xy[2]}))
        pencil_at_xy = sp.simplify(pencil_at_xy.subs(dict(zip(u, sol))))
        assert sp.simplify(pencil_at_xy - lifted) == sp.zeros(r)

    # C has full column rank, hence sum X_i=C^T C>0. Also run an exact LDL audit.
    slater = sp.simplify(sum(X, sp.zeros(r)) / t)
    assert sp.simplify(slater - C.T * C / t) == sp.zeros(r)
    _, D = slater.LDLdecomposition()
    diagonal = [sp.simplify(D[i, i]) for i in range(r)]
    assert all(d.is_positive for d in diagonal), diagonal
    return diagonal


def main():
    slater_diagonal = full_four_point_check()
    print("PASS: four-point involution, det L=0, rank L=3, L=UV^T")
    print("PASS: all 16 double-rank-one slack identities")
    print("PASS: exact order-3 pencil, one auxiliary, all four edge forms")
    print("PASS: two exact convex-combination fibers and Slater LDL")
    print("Slater LDL diagonal:", slater_diagonal)

    # tau(x)=(x+3)/(x-1), with three nonuniform paired orbits.
    a6 = [sp.Rational(6, 5), sp.Rational(3, 2), sp.Rational(2),
          sp.Rational(5), sp.Rational(9), sp.Rational(21)]
    _, R, C, D1, D2 = check_involution_scaling(a6, 1, 3)
    print("PASS: non-reflection six-point orbit, RLC=D1 L D2")
    print("det(R) det(C) =", sp.simplify(R.det() * C.det()),
          "; positive diagonal product nonzero =", sp.simplify(D1.det() * D2.det()) != 0)
    print("ALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
