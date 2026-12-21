#!/usr/bin/env python3
"""Exact and numerical checks for the polynomial moment-transfer theorem.

All symbolic checks are exact in SymPy.  LP checks use SciPy HiGHS and are
sanity checks only; the mathematical proof is in polynomial-moment-transfer.md.
"""
import random
import sympy as sp
import numpy as np
from scipy.optimize import linprog

random.seed(20261221)
t = sp.symbols('t')


def coeffs_nonneg(poly, var=t):
    p = sp.Poly(sp.expand(poly), var)
    return all(c >= 0 for c in p.all_coeffs())


def m7_homog_data(L):
    """M7 homogeneous lift of C({0,...,L-1}) for L>=3, k=ceil(log2 L).

    Returns k, weights c, cumulative sums A, local symbols
    [wj,xj,yj,d3,...,dk], and the 2k scalar inequalities (linear forms >=0).
    The equalities xj=sum d_i, yj=sum A_i d_i have been solved for d1,d2.
    """
    N = L - 1
    k = N.bit_length()  # ceil(log2 L)
    assert 2 ** (k - 1) <= N <= 2 ** k - 1
    eps = [(N >> (k - 1 - j)) & 1 for j in range(k)]
    S = [0]
    for e in eps:
        S.append(2 * S[-1] + e)
    c = [S[j + 1] - S[j] for j in range(k)]
    A = [sum(c[: j + 1]) for j in range(k)]
    assert S[-1] == N and all(c[j] >= sum(c[:j]) for j in range(k))
    wj, xj, yj = sp.symbols('wj xj yj')
    d = [None] + list(sp.symbols('d1:' + str(k + 1)))
    sol = sp.solve(
        [sp.Eq(xj, sum(d[1:])), sp.Eq(yj, sum(A[j - 1] * d[j] for j in range(1, k + 1)))],
        [d[1], d[2]], dict=True)[0]
    forms = []
    for j in range(1, k + 1):
        prev = sum(d[i] for i in range(1, j))
        forms.append(sp.expand(d[j].subs(sol)))
        forms.append(sp.expand((A[j - 1] * wj - 2 * prev - d[j]).subs(sol)))
    return k, c, A, [wj, xj, yj] + d[3:], forms


def vec(f, variables):
    p = sp.Poly(sp.expand(f), *variables)
    return [float(p.coeff_monomial(v)) for v in variables]


def check_m7_lifts():
    print("== M7 homogeneous lifts (LP sanity) ==")
    for L in (4, 8, 16):
        k, c, A, variables, forms = m7_homog_data(L)
        nv = len(variables)
        A_ub = [[-a for a in vec(f, variables)] for f in forms]
        b_ub = [0.0] * len(forms)
        vertex_ok = True
        for u in range(L):
            A_eq = [[1.0] + [0.0] * (nv - 1),
                    [0.0, 1.0] + [0.0] * (nv - 2),
                    [0.0, 0.0, 1.0] + [0.0] * (nv - 3)]
            b_eq = [1.0, float(u), float(u * u)]
            res = linprog([0.0] * nv, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq,
                          b_eq=b_eq, bounds=[(None, None)] * nv, method='highs')
            vertex_ok = vertex_ok and res.success
        maxerr = 0.0
        for _ in range(120):
            a, b = random.uniform(-1, 1), random.uniform(-1, 1)
            obj = [0.0, -a, -b] + [0.0] * (nv - 3)
            res = linprog(obj, A_ub=A_ub, b_ub=b_ub,
                          A_eq=[[1.0] + [0.0] * (nv - 1)], b_eq=[1.0],
                          bounds=[(None, None)] * nv, method='highs')
            assert res.success, res.message
            true = max(a * u + b * u * u for u in range(L))
            maxerr = max(maxerr, abs(-res.fun - true))
        assert vertex_ok and maxerr < 1e-8
        print(f"  L={L:2d}, k={k}, #ineq={2*k}, #aux={k-2}, "
              f"vertices_feasible={vertex_ok}, max_support_error={maxerr:.2e}")


def build_transfer_forms(L, P):
    """Build the (2d-1)*2k scalar inequalities for C(P({0,...,L-1}))."""
    d = sp.degree(P, t)
    p = [sp.expand(P).coeff(t, i) for i in range(d + 1)]
    P2 = sp.expand(P ** 2)
    q = [P2.coeff(t, i) for i in range(2 * d + 1)]
    assert p[d] != 0 and q[2 * d] == p[d] ** 2
    w, x, y = sp.symbols('w x y')
    m = list(sp.symbols('m0:' + str(2 * d + 1)))
    free = list(sp.symbols('z1:' + str(2 * d - 1)))  # 2d-2 free moments
    k, c, A, basevars, baseforms = m7_homog_data(L)
    wj, xj, yj = basevars[:3]
    aux_base = basevars[3:]
    # solve m[d], m[2d] from x=Lambda(P), y=Lambda(P^2)
    rep = {m[0]: w}
    free_idx = []
    idx = 0
    for r in range(1, 2 * d):
        if r != d:
            rep[m[r]] = free[idx]
            free_idx.append(r)
            idx += 1
    eqx = sp.Eq(x, sum(p[i] * m[i] for i in range(d + 1)))
    eqy = sp.Eq(y, sum(q[i] * m[i] for i in range(2 * d + 1)))
    sol = sp.solve([eqx, eqy], [m[d], m[2 * d]], dict=True)[0]
    sub = {m[0]: w}
    for r in range(1, 2 * d):
        if r != d:
            sub[m[r]] = rep[m[r]]
    sub[m[d]] = sp.expand(sol[m[d]].subs(rep))
    sub[m[2 * d]] = sp.expand(sol[m[2 * d]].subs(rep))
    assert sp.simplify(sp.expand(sum(p[i] * sub[m[i]] for i in range(d + 1)) - x)) == 0
    assert sp.simplify(sp.expand(sum(q[i] * sub[m[i]] for i in range(2 * d + 1)) - y)) == 0
    variables = [w, x, y] + free
    forms = []
    for j in range(2 * d - 1):
        if k - 2 > 0:
            aux_j = list(sp.symbols(f'a{j}_1:' + str(k - 1)))
        else:
            aux_j = []
        assert len(aux_j) == len(aux_base) == k - 2
        repl = {wj: sub[m[j]], xj: sub[m[j + 1]], yj: sub[m[j + 2]]}
        for idxv, v in enumerate(aux_base):
            repl[v] = aux_j[idxv]
        forms.extend([sp.expand(f.subs(repl)) for f in baseforms])
        variables.extend(aux_j)
    return d, k, c, A, variables, forms, free, sub


def check_exact_symbolic():
    print("== Exact quotient/facet identities ==")
    L = 4
    U = list(range(L))
    # For L=4, k=2, base forms in (wj,xj,yj) are (up to the stated positive factors):
    # [top/2, lower(1,2)/2, lower(0,1)/2, lower(2,3)/2]
    # in the order produced by m7_homog_data:
    # 0: (3x-y)/2 top(0,3); 1:(2w-3x+y)/2 lower(1,2);
    # 2:(y-x)/2 lower(0,1); 3:(6w-5x+y)/2 lower(2,3).
    facet_base_index = {(0, 1): 2, (1, 2): 1, (2, 3): 3, (0, 3): 0}
    P_strings = ['t**2', 't**3', 't**4', 't**5',
                 '1+2*t**3+t**5', '7+t**2+t**3', 't**3+t**2-5']
    w, x, y = sp.symbols('w x y')
    for Pstr in P_strings:
        P = sp.sympify(Pstr)
        d, k, c, A, variables, forms, free, sub = build_transfer_forms(L, P)
        V = [sp.Integer(P.subs(t, u)) for u in U]
        assert len(set(V)) == len(V)
        # quotient nonnegativity and identities
        qs = {}
        for i in range(len(V) - 1):
            a, b = U[i], U[i + 1]
            Q = sp.expand(sp.cancel(sp.expand((P - V[i]) * (P - V[i + 1])) / ((t - a) * (t - b))))
            assert coeffs_nonneg(Q)
            assert sp.simplify(sp.expand((P - V[i]) * (P - V[i + 1])) - (t - a) * (t - b) * Q) == 0
            qs[(a, b)] = Q
        a, b = U[0], U[-1]
        Qtop = sp.expand(sp.cancel(sp.expand((P - V[0]) * (P - V[-1])) / ((t - a) * (t - b))))
        assert coeffs_nonneg(Qtop)
        qs[(a, b)] = Qtop
        # exact facet = 2 * sum_j c_j * (corresponding copied M7 inequality)
        # base forms count 2k=4
        nbase = 2 * k
        facets = []
        for i in range(len(V) - 1):
            a, b = V[i], V[i + 1]
            facets.append((('low', i), sp.expand(y - (a + b) * x + a * b * w)))
        a, b = V[0], V[-1]
        facets.append((('top',), sp.expand((a + b) * x - a * b * w - y)))
        for key, Lfacet in facets:
            if key[0] == 'low':
                i = key[1]
                a, b = U[i], U[i + 1]
            else:
                a, b = U[0], U[-1]
            Q = qs[(a, b)]
            poly = sp.Poly(Q, t)
            coeff = [poly.coeff_monomial(t ** j) for j in range(2 * d - 1)]
            idx = facet_base_index[(a, b)]
            rhs = sp.expand(2 * sum(coeff[j] * forms[j * nbase + idx] for j in range(2 * d - 1)))
            assert sp.expand(Lfacet - rhs) == 0, (Pstr, key, sp.expand(Lfacet - rhs))
        print(f"  P={Pstr}: quotient coeffs nonnegative, all facet identities exact")


def check_transfer_lp():
    print("== Transfer lift (LP sanity) ==")
    for L, Pstr in [(4, 't**3'), (4, 't**5'), (8, 't**3'), (8, 't**5'),
                    (4, '7+t**2+t**3')]:
        P = sp.sympify(Pstr)
        d, k, c, A, variables, forms, free, sub = build_transfer_forms(L, P)
        nv = len(variables)
        A_ub = [[-a for a in vec(f, variables)] for f in forms]
        b_ub = [0.0] * len(forms)
        U = list(range(L))
        free_idx = [r for r in range(1, 2 * d) if r != d]
        # exact vertex fixed values; solve feasibility for auxiliary copy variables
        vertex_ok = True
        for u0 in U:
            vals = {variables[0]: 1.0, variables[1]: float(P.subs(t, u0)),
                    variables[2]: float(P.subs(t, u0) ** 2)}
            for idxz, r in enumerate(free_idx):
                vals[variables[3 + idxz]] = float(u0) ** r
            fixed = [i for i, v in enumerate(variables) if v in vals]
            freevar = [i for i in range(nv) if i not in fixed]
            A_sub, b_sub = [], []
            for row in A_ub:
                rhs = -sum(row[i] * vals[variables[i]] for i in fixed)
                A_sub.append([row[i] for i in freevar])
                b_sub.append(rhs)
            if freevar:
                res = linprog([0.0] * len(freevar), A_ub=A_sub, b_ub=b_sub,
                              bounds=[(None, None)] * len(freevar), method='highs')
                vertex_ok = vertex_ok and res.success
            else:
                vertex_ok = vertex_ok and all(b >= -1e-8 for b in b_sub)
        # support function comparison
        maxerr = 0.0
        for _ in range(100):
            a, b = random.uniform(-1, 1), random.uniform(-1, 1)
            obj = [0.0, -a, -b] + [0.0] * (nv - 3)
            res = linprog(obj, A_ub=A_ub, b_ub=b_ub,
                          A_eq=[[1.0] + [0.0] * (nv - 1)], b_eq=[1.0],
                          bounds=[(None, None)] * nv, method='highs')
            assert res.success, res.message
            true = max(a * float(P.subs(t, u)) + b * float(P.subs(t, u) ** 2) for u in U)
            maxerr = max(maxerr, abs(-res.fun - true))
        assert vertex_ok and maxerr < 1e-4
        print(f"  L={L}, P={Pstr}: d={d}, order={len(forms)} (={2*k*(2*d-1)}), "
              f"vars={nv}, vertices_feasible={vertex_ok}, max_support_error={maxerr:.2e}")


def check_local_family():
    print("== Local 5-local family checks ==")
    # Pauli-Z Walsh support weight check for binary weights B=sum 2^j P_j.
    for n, Pstr in [(4, 't**3'), (4, 't**5'), (5, 't**3'), (5, 't**5'),
                    (4, '1+2*t**3+t**5')]:
        P = sp.sympify(Pstr)
        d = sp.degree(P, t)
        assert d <= 5 and coeffs_nonneg(P)
        N = 2 ** n
        vals = [sp.Integer(P.subs(t, u)) for u in range(N)]
        assert len(set(vals)) == N
        # Walsh-Hadamard transform: coeff_S = 2^{-n} sum_x f(x) (-1)^{S.x}
        from fractions import Fraction
        arr = [sp.Rational(v) for v in vals]
        transformed = arr[:]
        step = 1
        while step < N:
            for i in range(0, N, 2 * step):
                for j in range(i, i + step):
                    x0, x1 = transformed[j], transformed[j + step]
                    transformed[j] = x0 + x1
                    transformed[j + step] = x0 - x1
            step *= 2
        max_weight = 0
        for mask, coeff in enumerate(transformed):
            if coeff != 0:
                wt = bin(mask).count('1')
                max_weight = max(max_weight, wt)
        assert max_weight <= d
        print(f"  n={n}, P={Pstr}: |spectrum|={N}, max Pauli-Z weight={max_weight} <= d={d}")
    print("  order/aux table for strict superincreasing 1-local base (n>=2):")
    for d in range(1, 6):
        print(f"    d={d}: order <= 2n*(2d-1) = {2*(2*d-1)}n, "
              f"aux <= (2d-1)(n-2)+(2d-2) = {(2*d-1)}n-{2*d}")


if __name__ == '__main__':
    check_m7_lifts()
    check_exact_symbolic()
    check_transfer_lp()
    check_local_family()
    print("ALL CHECKS PASSED")
