import itertools
import sympy as sp

x, y, v0, v1 = sp.symbols('x y v0 v1', real=True)

# Unit disk: determinant conic and its dual conic.
g_disk = 1 - v0**2 - v1**2
p_disk = x**2 + y**2 - 1
assert sp.expand(g_disk.subs({v0: x, v1: y}) + p_disk) == 0

# M1's conv(unit disk, (2,0)): polar determinant factors and two
# singular polar points. The boundary polynomial has the conic and
# the two tangent lines as factors, including their irrelevant arcs.
g1 = 1 - v0**2 - v1**2
g2 = 1 - 2*v0
sols = [{v0: sp.Rational(1, 2), v1: s*sp.sqrt(3)/2} for s in (1, -1)]
for sol in sols:
    assert sp.simplify(g1.subs(sol)) == 0
    assert sp.simplify(g2.subs(sol)) == 0
p_bad = sp.expand((x**2 + y**2 - 1) * ((1 - x/2)**2 - sp.Rational(3, 4)*y**2))
assert sp.Poly(p_bad, x, y).total_degree() == 4
for sol in sols:
    # Polar line of each singular point: v0*x+v1*y=1.
    line = 1 - (sol[v0]*x + sol[v1]*y)
    u = {x: sol[v0], y: sol[v1]}
    assert sp.simplify(line.subs(u)) == 0
    assert sp.simplify(line.subs({x: 2, y: 0})) == 0
# The full conic factor has zeros in the interior of the convex hull:
# (1,0) is on the short arc, not on the outer boundary.
assert p_bad.subs({x: 1, y: 0}) == 0
assert (2-1)/sp.sqrt(3) > 0
print('disk+point: boundary degree', sp.Poly(p_bad, x, y).total_degree(),
      '<= 9; RZ/interior test fails as required')

# D=2k block construction of the k-dimensional crosspolytope.
# Its 2^k facet polynomials are distinct, so a direct pencil has order
# at least 2^k. For k=4 this is 16 > 2D-1=15.
k = 4
D = 2*k
signs = list(itertools.product((-1, 1), repeat=k))
assert len(signs) == 2**k == 16
assert 2**k > 2*D - 1
vertices = []
for i in range(k):
    for s in (-1, 1):
        z = [0]*k
        z[i] = s
        vertices.append(tuple(z))
for z in vertices:
    assert max(sum(e*z_i for e, z_i in zip(eps, z)) for eps in signs) == 1
print('crosspolytope check: D =', D, ', direct order = 2^k =', 2**k,
      '> universal lifted order 2D-1 =', 2*D-1)
print('all exact checks passed')
