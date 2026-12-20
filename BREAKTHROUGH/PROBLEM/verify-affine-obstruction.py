import itertools
import sympy as sp

pts = [tuple(int(i in S) for i in range(4))
       for S in itertools.combinations(range(4), 2)]
weights = [sp.Rational(2, 27), sp.Rational(5, 27), sp.Rational(4, 27),
           sp.Rational(18, 27), sp.Rational(-1, 27), sp.Rational(-1, 27)]
N = sp.Matrix([[27,11,19,22,2], [11,11,2,5,4], [19,2,19,18,-1],
               [22,5,18,22,-1], [2,4,-1,-1,2]])
M = N / 27
assert all(sum(x) == 2 for x in pts)
value = 0
# Direct assembly avoids any optimizer.
Assembled = sum((mu * sp.Matrix([1, *x]) * sp.Matrix([1, *x]).T
                 for x, mu in zip(pts, weights)), sp.zeros(5))
assert Assembled == M
assert sum(weights) == 1
v = sp.Matrix([-2,1,1,1,1])
assert N*v == sp.zeros(5,1)
assert [N[:k,:k].det() for k in range(1,5)] == [27,176,101,2]
for x, mu in zip(pts, weights):
    C = x[0] + 2*x[1] + 4*x[2] + 8*x[3]
    value += mu * (C-5) * (C-6)
assert value == sp.Rational(-2,27)
assert [N[i,i+1:].det() for i in []] == []
print('Exact checks passed: assembled M, total mass 1, Nv=0,')
print('leading minors (N, top-left 4x4) =', [N[:k,:k].det() for k in range(1,5)])
print('Lambda((C-5)(C-6)) =', value)
print('Signed masses times f =', [(x, w*(C-5)*(C-6)) for x,w in zip(pts,weights)
                                  for C in [x[0]+2*x[1]+4*x[2]+8*x[3]]])
