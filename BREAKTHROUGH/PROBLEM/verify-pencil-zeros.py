import sympy as sp

a, b = sp.symbols('a b')

def multiplicity(poly, var):
    ans = 0
    poly = sp.expand(poly)
    while poly != 0 and sp.expand(poly.subs(var, 0)) == 0:
        ans += 1
        poly = sp.cancel(poly / var)
    return ans

cases = [
    (sp.diag(1, 0), sp.diag(0, 1)),
    (sp.diag(1, 0), sp.Matrix([[1, 1], [1, 1]])),
    (sp.diag(2, 1, 0), sp.diag(0, 1, 2)),
    (sp.diag(2, 1, 0), sp.Matrix([[1, 0, 1], [0, 1, 0], [1, 0, 2]])),
]
for U, V in cases:
    H = sp.expand((a*U + b*V).det())
    assert H != 0
    d = U.rows
    ra, rb = U.rank(), V.rank()
    ma = multiplicity(H, b)
    mb = multiplicity(H, a)
    g = ra + rb - d
    assert (ma, mb) == (d-ra, d-rb), (H, ma, mb, d-ra, d-rb)
    assert ma + mb + g == d
    print({'det': str(H), 'ranks': (ra, rb), 'multiplicities': (ma, mb), 'intersection_dim': g})

print('scalar affine identity: q(t)=(t-t0)*slope when q(t0)=0')
print('all exact determinant checks passed')
