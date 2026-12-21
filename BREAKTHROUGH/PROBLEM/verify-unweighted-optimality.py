"""Reproducible audit for the unweighted moment-kernel optimality note.

The linear-system and first-nonzero-moment checks are exact over QQ.
The full split-spectrum pencil has exact QQ coefficients; floating point is
used only for its independent numerical edge/projection audit.
"""
from pathlib import Path
import importlib.util
import numpy as np
import sympy as sp
from sympy.polys.numberfields.galoisgroups import galois_group

T = sp.symbols("T")
x, y = sp.symbols("x y")

# Reuse only the elementary polynomial/power-sum helpers from M104.
ROOT = Path(__file__).resolve().parents[2]
HELPER = ROOT / "BREAKTHROUGH/PROBLEM/verify-half-order-rational-lift.py"
spec = importlib.util.spec_from_file_location("m104_helpers", HELPER)
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)


def exact_edge_matrix(E):
    """Matrix of sum_T q_e*p_T'*z, with z indexed by the full spectrum."""
    E = [sp.Rational(a) for a in E]
    t = len(E)
    rows = []
    edge_polys = []
    for e in range(t):
        Z = (E[e], E[e + 1]) if e < t - 1 else (E[0], E[-1])
        ids = [i for i in range(t) if i not in (e, e + 1)] if e < t - 1 else list(range(1, t - 1))
        Ts = [E[i] for i in ids]
        p = sp.prod(T - a for a in Ts)
        dp = sp.diff(p, T)
        q = (T - Z[0]) * (T - Z[1]) if e < t - 1 else (T - Z[0]) * (Z[1] - T)
        row = [sp.Integer(0)] * t
        for i, a in zip(ids, Ts):
            row[i] = sp.expand(q * dp).subs(T, a)
        rows.append(row)
        edge_polys.append((ids, Ts, p, dp, q))
    return sp.Matrix(rows), edge_polys


def audit_alternating_systems():
    examples = [
        [0, 1, 2, 3],
        [0, 2, 3, 7, 9],
        [0, 2, 3, 7, 8, 10],
        [0, 1, 2, 4, 7, 8, 11],
        [0, 2, 5, 6, 9, 11, 13, 17],
        [0, 1, 2, 3, 5, 8, 12, 13, 16],
    ]
    for E in examples:
        t = len(E)
        A, edge_data = exact_edge_matrix(E)
        expected_rank = t if t % 2 else t - 1
        assert A.rank() == expected_rank, (E, A.rank(), A.nullspace())
        f = sp.prod(T - sp.Rational(a) for a in E)
        df = sp.diff(f, T)
        z0 = sp.Matrix([1 / abs(df.subs(T, a)) for a in E])
        if t % 2 == 0:
            assert A * z0 == sp.zeros(t, 1)
            ns = A.nullspace()
            assert len(ns) == 1
            # The single null vector is the baseline ray, not an extra direction.
            ratios = [sp.simplify(ns[0][i] / z0[i]) for i in range(t)]
            assert all(sp.simplify(v - ratios[0]) == 0 for v in ratios)
        else:
            assert A * z0 != sp.zeros(t, 1)
            assert A.nullspace() == []

        # First potentially nonzero moment: sum x^ell R/p' = leading(R),
        # where ell=r-1-deg(R).  All smaller moments vanish identically.
        r = t - 2
        for ids, Ts, p, dp, q in edge_data:
            for R in (T ** max(0, r - 2) + 2 * T + 3, 5 * T ** 2 + T - 1):
                R = sp.Poly(sp.expand(R), T)
                delta = R.degree()
                if delta > r - 1:
                    continue
                ell = r - 1 - delta
                moment = sp.simplify(sum(a ** ell * R.as_expr().subs(T, a) / dp.subs(T, a) for a in Ts))
                assert moment == R.LC(), (E, delta, moment, R.LC())
                for small in range(ell):
                    val = sp.simplify(sum(a ** small * R.as_expr().subs(T, a) / dp.subs(T, a) for a in Ts))
                    assert val == 0
        print(f"PASS exact alternating/moment audit: t={t}, rank={A.rank()}")


def audit_explicit_s6():
    f = sp.Poly(T ** 6 - 28 * T ** 5 + 293 * T ** 4 - 1394 * T ** 3
                + 2856 * T ** 2 - 1728 * T - 30, T)
    assert f.is_irreducible
    assert sp.gcd(f, sp.diff(f, T)) == 1
    assert len(sp.real_roots(f)) == 6
    name = galois_group(f, T, by_name=True)[0].name
    assert name == "S6"
    print("PASS explicit totally real S6 polynomial:", f.as_expr())


def h_T_numeric(Ts):
    r = len(Ts)
    ans = m.P([0.0])
    for k in range(r):
        others = [Ts[j] for j in range(r) if j != k]
        term = m.poly_from_roots(others)
        ans = ans + ((-1) ** (r - 1 - k)) * term
    return ans


def audit_split_six_root_pencil():
    # Even t=6, r=4, d=1.  The baseline weights are QQ-interpolable,
    # so the lower order d+3=4 (rather than M104's 5) is available.
    E = [0, 2, 3, 7, 8, 10]
    t = len(E)
    r, D = t - 2, (t - 3) // 2
    L, s = r - 2 - D, D + 3
    assert (r, D, L, s, t - 3) == (4, 1, 1, 4, 3)
    f = sp.Poly(sp.expand(sp.prod(T - a for a in E)), T).monic().as_expr()
    df = sp.diff(f, T)
    h_values = [abs(df.subs(T, a)) for a in E]
    h = sp.expand(sp.interpolate(list(zip(E, h_values)), T))
    assert all(c.is_rational for c in sp.Poly(h, T).all_coeffs())
    assert all(h.subs(T, a) == v for a, v in zip(E, h_values))
    print("t,r,D,L,order,aux =", (t, r, D, L, s, t - 3))
    print("exact baseline h(T) =", h)

    a = np.array(E, dtype=float)
    hv = np.array(h_values, dtype=float)
    ps = m.companion_power_sums(f, 3 * t + 12)
    rows = [[ps[l + k] for k in range(t)] for l in range(L + 1)]
    Pb = sp.Matrix(rows).nullspace()
    assert len(Pb) == s
    gs = [sum(v[k, 0] * T ** k for k in range(t)) for v in Pb]
    B = np.array([[float(g.subs(T, z)) for g in gs] for z in a])
    assert np.linalg.matrix_rank(B) == s
    Us = [hv[i] * np.outer(B[i], B[i]) for i in range(t)]

    max_Herr = max_Berr = max_Serr = max_SOSerr = max_moment = 0.0
    for j in range(t):
        z, ids, Ts, pT, q = m.edge_data(a, j)
        ys = q(Ts) * pT.deriv()(Ts) ** 2 / hv[ids]
        H = h_T_numeric(Ts)
        F, G = m.sos2(H)
        max_Herr = max(max_Herr, float(np.max(np.abs(H(Ts) - ys))))
        grid = np.linspace(a[0] - 2, a[-1] + 2, 301)
        assert np.min(H(grid)) > 0
        max_SOSerr = max(max_SOSerr, float(np.max(np.abs(F(grid) ** 2 + G(grid) ** 2 - H(grid)))))
        W = np.zeros((s, s))
        for R in (F, G):
            v = np.zeros(t)
            v[ids] = R(Ts) / pT.deriv()(Ts)
            for ell in range(L + 1):
                max_moment = max(max_moment, abs(float(np.sum(a ** ell * v))))
            w, *_ = np.linalg.lstsq(B, v, rcond=None)
            max_Berr = max(max_Berr, float(np.max(np.abs(B @ w - v))))
            W += np.outer(w, w)
        slack = np.array([np.sum(Us[i] * W) for i in range(t)])
        target = q(a)
        max_Serr = max(max_Serr, float(np.max(np.abs(slack - target))))
        assert np.linalg.eigvalsh(W)[0] > -1e-7
    print("max H/SOS/moment/basis/slack errors =", (max_Herr, max_SOSerr, max_moment, max_Berr, max_Serr))

    us = sp.symbols("u0:" + str(t - 3))
    G3 = sp.Matrix(3, 3, lambda i, j: ps[i + j])
    alpha = (sp.Matrix([[1, T, T ** 2]]) * G3.inv() * sp.Matrix([1, x, y]))[0, 0]
    Nrows = [[ps[l + k] for k in range(t)] for l in range(3)]
    Nb = sp.Matrix(Nrows).nullspace()
    assert len(Nb) == t - 3
    kappas = [sum(v[k, 0] * T ** k for k in range(t)) for v in Nb]
    c = alpha + sum(us[i] * kappas[i] for i in range(t - 3))
    X = sp.Matrix(s, s, lambda i, j: m.tau(c * h * gs[i] * gs[j], ps))
    assert all(coeff.is_rational for entry in X for coeff in sp.Poly(entry, x, y, *us).coeffs())

    # Exact convex-fibre checks avoid ill-conditioned floating cancellation
    # in the large power-sum coefficients.  Every substitution is over QQ.
    Kmat = sp.Matrix(t, t - 3, lambda i, j: kappas[j].subs(T, E[i]))
    beta_vectors = [sp.Matrix([sp.Rational(1, t)] * t)]
    beta_vectors += [sp.Matrix([int(i == j) for i in range(t)]) for j in range(t)]
    beta_vectors += [sp.Matrix([sp.Rational(1, 2) if i in (0, j) else 0 for i in range(t)]) for j in range(1, t)]
    centroid_X = None
    for beta in beta_vectors:
        xx = sp.expand(sum(beta[i] * E[i] for i in range(t)))
        yy = sp.expand(sum(beta[i] * E[i] ** 2 for i in range(t)))
        av = sp.Matrix([sp.expand(alpha.subs({T: E[i], x: xx, y: yy})) for i in range(t)])
        uv = (Kmat.T * Kmat).inv() * Kmat.T * (beta - av)
        assert sp.expand(Kmat * uv - (beta - av)) == sp.zeros(t, 1)
        sub = {x: xx, y: yy}
        sub.update({us[i]: uv[i] for i in range(t - 3)})
        XX = X.subs(sub).applyfunc(sp.expand)
        target = sp.Matrix(s, s, lambda aa, bb: sp.expand(
            sum(beta[i] * h_values[i] * gs[aa].subs(T, E[i]) * gs[bb].subs(T, E[i]) for i in range(t))))
        assert XX == target
        if centroid_X is None:
            centroid_X = XX
    Lldl, Dldl = centroid_X.LDLdecomposition()
    assert Lldl * Dldl * Lldl.T == centroid_X
    assert all(Dldl[i, i] > 0 for i in range(s))
    print("exact QQ convex fibres checked =", len(beta_vectors))
    print("exact Slater LDL diagonal =", list(Dldl.diagonal()))
    assert max_Herr < 2e-7 and max_SOSerr < 2e-6 and max_moment < 2e-7
    assert max_Berr < 2e-7 and max_Serr < 2e-6
    print("PASS full exact-QQ order-4 split-spectrum pencil")


if __name__ == "__main__":
    audit_alternating_systems()
    audit_explicit_s6()
    audit_split_six_root_pencil()
