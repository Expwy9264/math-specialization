"""Exact checks for quartic-rational-lift.md (SymPy only)."""
import sympy as sp

x, y, z1, z2, t = sp.symbols("x y z1 z2 t")


def vech3(M):
    return sp.Matrix([M[i, j] for i in range(3) for j in range(i, 3)])


def check_split_spectrum(E):
    assert len(E) == 4 and len(set(E)) == 4
    E = list(map(sp.Rational, E))
    a, b, c, d = E
    quad = [lambda u, a=a, b=b: (u-a)*(u-b),
            lambda u, b=b, c=c: (u-b)*(u-c),
            lambda u, c=c, d=d: (u-c)*(u-d),
            lambda u, a=a, d=d: (u-a)*(d-u)]
    S = sp.Matrix([[sp.expand(quad[j](u)) for j in range(4)] for u in E])
    # For these examples the positive entrywise square root has rank three.
    B = S.applyfunc(sp.sqrt)
    assert B.rank() == 3
    C = B[:, :3]
    assert C.rank() == 3
    last = C.LUsolve(B[:, 3])
    D = sp.eye(4, 3)
    D[3, :] = last.T
    assert sp.simplify(C*D.T-B) == sp.zeros(4)
    U = [C[i, :].T*C[i, :] for i in range(4)]
    W = [D[j, :].T*D[j, :] for j in range(4)]
    assert all(sp.expand((U[i]*W[j]).trace()-S[i, j]) == 0
               for i in range(4) for j in range(4))

    bx = sum(E)/4
    by = sum(u*u for u in E)/4
    P = sp.Matrix([[1]*4,
                   [u-bx for u in E],
                   [u*u-by for u in E]])
    V = sp.Matrix.hstack(*[vech3(u) for u in U])
    assert V.rank() == 4
    R = P.T*(P*P.T).inv()
    k = P.nullspace()[0]
    Q0 = sp.simplify(sum((k[i]*U[i] for i in range(4)), sp.zeros(3)))
    assert Q0.rank() == 2
    assert sorted(sp.sign(v) for v in Q0.eigenvals() if v != 0) == [-1, 1]

    coeff = sp.simplify(R[:, 0]+z1*R[:, 1]+z2*R[:, 2]+t*k)
    X = sp.simplify(sum((coeff[i]*U[i] for i in range(4)), sp.zeros(3)))
    F = sp.expand(X.det())
    assert sp.degree(F, t) == 2
    aa = sp.expand(F.coeff(t, 2))
    bb = sp.expand(F.coeff(t, 1))
    cc = sp.expand(F.coeff(t, 0))
    Delta = sp.factor(bb**2-4*aa*cc)
    zz = {z1: x-bx, z2: y-by}
    Delta_xy = sp.factor(Delta.subs(zz))
    edges = [y-(E[i]+E[(i+1) % 4])*x+E[i]*E[(i+1) % 4]
             for i in range(3)]
    # The upper edge has the opposite inward sign, immaterial for divisibility.
    edges.append(y-(E[0]+E[3])*x+E[0]*E[3])
    product = sp.expand(sp.prod(edges))
    ratio = sp.simplify(Delta_xy/product)
    assert ratio.free_symbols == set(), (E, Delta_xy, ratio)
    # Every interior two-root discriminant is nonzero as a polynomial.
    assert Delta_xy != 0
    # Res_t(F,F_t) contains the additional spurious leading-coefficient factor.
    resultant = sp.factor(sp.resultant(F, sp.diff(F, t), t))
    assert sp.simplify(resultant.subs(zz)/(aa.subs(zz)*Delta_xy)).free_symbols == set()
    print("spectrum", E, ": slack, rank-2 auxiliary, discriminant and resultant OK")
    print("  Delta/(product of edges) =", ratio)


def check_m94_quartic():
    T = sp.symbols("T")
    f = sp.Poly(T**4-T**3-53*T**2+54*T+390, T)
    assert len(sp.real_roots(f)) == 4
    G, alt = sp.galois_group(f, by_name=True)
    assert G.name == "S4" and alt is False
    print("M94 quartic: four real roots and Galois group S4 OK")


if __name__ == "__main__":
    check_split_spectrum([0, 1, 2, 3])
    check_split_spectrum([0, 1, 2, 4])
    check_m94_quartic()
