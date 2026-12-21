"""Audit the formulas in k-square-unweighted-optimality.md.

Exact SymPy is used for the alternating linear systems and the S4 example.
Numpy is used only for independent numerical checks of the canonical real
certificates.  The general proofs do not depend on these computations.
"""
import numpy as np
import sympy as sp
from numpy.polynomial import Polynomial as P


def from_roots(nodes):
    ans = P([1.0])
    for x in nodes:
        ans = ans * P([-float(x), 1.0])
    return ans


def trim(p, tol=2e-8):
    c = p.coef.copy()
    c[np.abs(c) < tol] = 0.0
    return P(c).trim(tol)


def alternating_h(nodes):
    """M96's h_T: h_T(x_i)=|p_T'(x_i)| and h_T>0."""
    r = len(nodes)
    ans = P([0.0])
    for i in range(r):
        others = [nodes[j] for j in range(r) if j != i]
        ans = ans + ((-1) ** (r - (i + 1))) * from_roots(others)
    return trim(ans)


def edge_data(a, e):
    t = len(a)
    ends = (e, e + 1) if e < t - 1 else (0, t - 1)
    ids = [i for i in range(t) if i not in ends]
    nodes = a[ids]
    p = from_roots(nodes)
    if e < t - 1:
        q = P([-a[e], 1.0]) * P([-a[e + 1], 1.0])
    else:
        q = P([-a[0], 1.0]) * P([a[-1], -1.0])
    return ends, ids, nodes, p, q


def sos2(h):
    """Real F,G with F^2+G^2=h for a strictly positive real polynomial h."""
    c = h.coef
    deg = len(c) - 1
    if deg == 0:
        assert c[0] > 0
        return P([np.sqrt(c[0])]), P([0.0])
    assert deg % 2 == 0 and c[-1] > 0
    roots = np.roots(c[::-1])
    assert np.min(np.abs(roots.imag)) > 1e-7, "h has a real root"
    top = roots[roots.imag > 1e-7]
    assert len(top) * 2 == len(roots)
    z = np.poly(top) * np.sqrt(c[-1])
    return trim(P(z.real[::-1])), trim(P(z.imag[::-1]))


def numerical_certificate(a):
    t = len(a)
    r = t - 2
    D = max(0, (t - 3) // 2)
    L = r - 2 - D
    s = D + 3
    assert s == (t + 3) // 2
    f = from_roots(a)
    fp = f.deriv()
    F = np.abs(fp(a))

    max_value_error = 0.0
    max_moment_error = 0.0
    max_sos_error = 0.0
    max_degree_defect = 0
    for e in range(t):
        ends, ids, nodes, p, q = edge_data(a, e)
        pp = p.deriv()
        h = alternating_h(nodes)
        assert len(h.coef) - 1 <= 2 * D
        assert np.min(h(nodes)) > 0
        max_degree_defect = max(max_degree_defect, 2 * D - (len(h.coef) - 1))
        assert np.max(np.abs(h(nodes) - np.abs(pp(nodes)))) < 2e-6
        u, v = sos2(h)
        assert len(u.coef) - 1 <= D and len(v.coef) - 1 <= D
        recon = trim(u * u + v * v - h)
        max_sos_error = max(max_sos_error, float(np.max(np.abs(recon.coef))))

        psi = []
        for R in (u, v):
            w = np.zeros(t)
            w[ids] = R(nodes) / pp(nodes)
            psi.append(w)
        predicted = F * (psi[0] ** 2 + psi[1] ** 2)
        target = q(a)
        scale = max(1.0, float(np.max(np.abs(target))))
        max_value_error = max(max_value_error, float(np.max(np.abs(predicted - target))) / scale)
        for ell in range(L + 1):
            for w in psi:
                moment = np.sum((a ** ell) * w)
                max_moment_error = max(max_moment_error, abs(float(moment)))

    # A rational nullspace basis (the nodes are integers) and the Slater matrix.
    rows = [[int(x) ** ell for x in a] for ell in range(L + 1)]
    ns = sp.Matrix(rows).nullspace()
    assert len(ns) == s
    B = np.array([[float(ns[j][i, 0]) for j in range(s)] for i in range(t)])
    assert np.linalg.matrix_rank(B) == s
    X0 = B.T @ np.diag(F) @ B / t
    slater = float(np.min(np.linalg.eigvalsh((X0 + X0.T) / 2)))
    assert slater > 0
    three_moments = sp.Matrix([[int(x) ** ell for x in a] for ell in range(3)])
    assert t - three_moments.rank() == t - 3
    return max_value_error, max_moment_error, max_sos_error, slater


def edge_node_sets(t):
    ans = []
    for e in range(t):
        ends = (e, e + 1) if e < t - 1 else (0, t - 1)
        ans.append([i for i in range(t) if i not in ends])
    return ans


def check_even_alternating_system(t):
    """The divided-difference equations at the even-t real minimum."""
    assert t % 2 == 0 and t >= 4
    r = t - 2
    rows = []
    for ids in edge_node_sets(t):
        row = [0] * t
        for i in ids:
            # Positions in the proof are i+1; multiply by the fixed sign (-1)^r.
            row[i] = sp.Integer((-1) ** (r - (i + 1)))
        rows.append(row)
    ns = sp.Matrix(rows).nullspace()
    assert len(ns) == 1, (t, ns)
    v = ns[0]
    assert all(v[i, 0] == v[0, 0] for i in range(t))
    assert v[0, 0] != 0
    return v


def check_order_formulas():
    for t in range(3, 101):
        D = max(0, (t - 3) // 2)
        s0 = D + 3
        assert s0 == (t + 3) // 2
        s1 = t // 2 + 2
        assert s1 - s0 == (1 if t % 2 == 0 and t >= 4 else 0)


def check_galois_sign_probe(t):
    eps = [(-1) ** (t - (i + 1)) for i in range(t)]
    perm = list(range(t))
    perm[0], perm[1] = perm[1], perm[0]
    at_moved = eps[perm[0]] * eps[0]
    at_fixed = eps[perm[2]] * eps[2]
    assert at_moved == -1 and at_fixed == 1
    return at_moved, at_fixed


def check_s4_example():
    x = sp.symbols("x")
    f = x**4 - x**3 - 53*x**2 + 54*x + 390
    assert len(sp.real_roots(f)) == 4
    group, _ = sp.polys.numberfields.galois_group(f, x)
    assert group.order() == 24
    assert check_galois_sign_probe(4) == (-1, 1)
    return f, group.order()


def main():
    check_order_formulas()
    spectra = {
        4: np.array([-2.0, 0.0, 1.0, 3.0]),
        5: np.array([-2.0, -1.0, 0.0, 2.0, 3.0]),
        6: np.array([-3.0, -1.0, 0.0, 2.0, 3.0, 5.0]),
        7: np.array([-3.0, -2.0, 0.0, 1.0, 3.0, 4.0, 6.0]),
        8: np.array([-4.0, -2.0, -1.0, 1.0, 2.0, 4.0, 5.0, 7.0]),
        9: np.array([-4.0, -3.0, -1.0, 0.0, 2.0, 3.0, 5.0, 6.0, 8.0]),
    }
    for t, a in spectra.items():
        errors = numerical_certificate(a)
        print(f"t={t}: value/moment/SOS errors={errors[:3]}, Slater min eig={errors[3]:.6g}")
        assert errors[0] < 3e-7
        assert errors[1] < 3e-6
        assert errors[2] < 3e-6
    for t in range(4, 13, 2):
        check_even_alternating_system(t)
        print(f"t={t}: even minimal-weight nullspace is exactly span(1,...,1)")
    for t in range(4, 13, 2):
        assert check_galois_sign_probe(t) == (-1, 1)
    f, order = check_s4_example()
    print(f"S4 example {f} has four real roots and Galois group order {order}")
    print("PASS: all exact and numerical audits")


if __name__ == "__main__":
    main()
