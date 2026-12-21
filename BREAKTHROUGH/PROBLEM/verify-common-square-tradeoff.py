#!/usr/bin/env python3
"""Exact checks for proof.md.  Finite checks supplement, not replace, the proof."""
import sympy as sp


def q(z, a, b):
    return sp.expand((z-a)*(z-b))


def exterior(a, b, L, R, z):
    if z < L:
        return sp.expand((L-z)**2 + (a+b-2*L)*(L-z) + (a-L)*(b-L))
    if z > R:
        return sp.expand((z-R)**2 + (2*R-a-b)*(z-R) + (R-a)*(R-b))
    return None


def check_exterior():
    spectra = [[-4, -1, 0, 3, 8, 9, 15], [1, 2, 5, 6, 12, 20, 21, 30]]
    count = 0
    for E in map(sp.Matrix, spectra):
        E = list(E)
        for p in range(len(E)-1):
            for n in range(1, len(E)-p):
                L, R = E[p], E[p+n]
                for j in range(p, p+n):
                    a, b = E[j], E[j+1]
                    for z in E:
                        if z < L:
                            assert a+b-2*L >= 0 and (a-L)*(b-L) >= 0
                        if z > R:
                            assert 2*R-a-b >= 0 and (R-a)*(R-b) >= 0
                        ext = exterior(a, b, L, R, z)
                        if ext is not None:
                            assert sp.expand(ext-q(z, a, b)) == 0
                            count += 1
    print(f"exterior identities: {count} exact point/edge checks passed")


def grouped_certificate(E, N):
    """Direct diagonal local certificates + the six exterior functions.

    Returns a formal common basis and, for every edge, at most seven terms
    (coefficient, basis index).  The local blocks have at most N lower edges.
    """
    E = list(map(sp.Integer, E))
    t = len(E)
    basis = []
    terms = {j: [] for j in range(t)}

    def add_function(values):
        idx = len(basis)
        basis.append(sp.Matrix(values))
        return idx

    for p in range(0, t-1, N):
        n = min(N, t-1-p)
        L, R = E[p], E[p+n]
        # One direct-diagonal square-root function for each local lower edge.
        local = {}
        for j in range(p, p+n):
            vals = [sp.sqrt(q(z, E[j], E[j+1])) if p <= E.index(z) <= p+n else 0
                    for z in E]
            local[j] = add_function(vals)
        # The six common exterior functions.
        lv = [[L-z if z < L else 0 for z in E],
              [sp.sqrt(L-z) if z < L else 0 for z in E],
              [1 if z < L else 0 for z in E]]
        rv = [[z-R if z > R else 0 for z in E],
              [sp.sqrt(z-R) if z > R else 0 for z in E],
              [1 if z > R else 0 for z in E]]
        li = [add_function(v) for v in lv]
        ri = [add_function(v) for v in rv]
        for j in range(p, p+n):
            a, b = E[j], E[j+1]
            terms[j] = [(sp.Integer(1), local[j]),
                        (sp.Integer(1), li[0]),
                        (sp.sqrt(a+b-2*L), li[1]),
                        (sp.sqrt((a-L)*(b-L)), li[2]),
                        (sp.Integer(1), ri[0]),
                        (sp.sqrt(2*R-a-b), ri[1]),
                        (sp.sqrt((R-a)*(R-b)), ri[2])]
    top = add_function([sp.sqrt((z-E[0])*(E[-1]-z)) for z in E])
    terms[t-1] = [(sp.Integer(1), top)]
    return basis, terms


def check_grouped():
    total = 0
    for E, N in [([-4, -1, 0, 3, 8, 9, 15], 3),
                 ([1, 2, 5, 6, 12, 20, 21, 30], 1),
                 ([-3, -2, 1, 4, 5], 2)]:
        basis, terms = grouped_certificate(E, N)
        t = len(E)
        for j in range(t-1):
            a, b = E[j], E[j+1]
            assert len(terms[j]) <= 7
            for i, z in enumerate(E):
                got = sum(c**2*basis[idx][i]**2 for c, idx in terms[j])
                assert sp.simplify(got-q(z, a, b)) == 0, (E, N, j, z)
                total += 1
        assert len(terms[t-1]) == 1
        for i, z in enumerate(E):
            got = sum(c**2*basis[idx][i]**2 for c, idx in terms[t-1])
            assert sp.simplify(got-(z-E[0])*(E[-1]-z)) == 0
            total += 1
    print(f"grouped full-spectrum certificates: {total} exact evaluations passed")


def check_psd_conversion():
    # Rational orthogonal conjugation gives nontrivial, exactly computable square roots.
    Q = sp.Matrix([[sp.Rational(3, 5), sp.Rational(4, 5)],
                   [-sp.Rational(4, 5), sp.Rational(3, 5)]])
    P = sp.Matrix([[sp.Rational(5, 13), sp.Rational(12, 13)],
                   [-sp.Rational(12, 13), sp.Rational(5, 13)]])
    H = Q*sp.diag(2, 3)*Q.T
    U = sp.simplify(H*H)
    R = P*sp.diag(2, 0)*P.T
    W = sp.simplify(R*R)
    assert W.rank() == 1
    lhs = sp.trace(U*W)
    rhs = sum((H*R)[a, c]**2 for a in range(2) for c in range(2))
    assert sp.simplify(lhs-rhs) == 0
    # In the spectral basis of W, only rank(W) columns contribute.
    Hs = sp.simplify(P.T*H*P)
    Rs = sp.diag(2, 0)
    rhs_spectral = sum((Hs*Rs)[a, c]**2 for a in range(2) for c in range(2))
    assert sp.simplify(lhs-rhs_spectral) == 0
    nonzero_columns = sum(1 for c in range(2) if any(Rs[b, c] != 0 for b in range(2)))
    assert nonzero_columns == W.rank()
    assert 2*nonzero_columns <= 2*W.rank()
    print("PSD-to-squares Frobenius conversion: exact identity and s*rank(W) count passed")


if __name__ == "__main__":
    check_exterior()
    check_grouped()
    check_psd_conversion()
    print("all checks passed")
