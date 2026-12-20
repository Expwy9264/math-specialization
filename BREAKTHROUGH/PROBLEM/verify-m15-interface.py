import math
from fractions import Fraction
import sympy as sp

print("== 1. Four-edge block rank obstruction ==")
# Edges (0,1),(1,2),(2,3),(3,4)
edges = [(i, i+1) for i in range(4)]
# W_I columns: 1, a+b, a*b
W = sp.Matrix([
    [1, a+b, a*b] for (a,b) in edges
])
print("W_I =")
sp.pprint(W)
print("rank(W_I) =", W.rank())

u = sp.Matrix([0,1,0,0])  # a legitimate row coordinate vector
M_aug = W.row_join(u)
print("rank([W_I | e_2]) =", M_aug.rank())
assert W.rank() == 3 and M_aug.rank() == 4

# Verify the small-coherence rotated-frame example.
# r even, p=2r; block I uses e_j, block J uses c e_j + sqrt(1-c^2) f_j.
r = 4
c2 = sp.Rational(1, 2*r)
c = sp.sqrt(c2)
s = sp.sqrt(1-c2)
# Build 2r vectors symbolically
vecI = []
vecJ = []
p = 2*r
for j in range(r):
    vi = [sp.Integer(0)]*p
    vi[j] = sp.Integer(1)
    vecI.append(sp.Matrix(vi))
    vj = [sp.Integer(0)]*p
    vj[j] = c
    vj[r+j] = s
    vecJ.append(sp.Matrix(vj))

def tr_proj(x, y):
    # Tr((x x^T)(y y^T)) = (x^T y)^2 for real vectors
    return sp.simplify((x.T*y)[0]**2)

for j in range(r):
    for k in range(r):
        assert sp.simplify(tr_proj(vecI[j], vecI[k]) - (1 if j==k else 0)) == 0
        assert sp.simplify(tr_proj(vecJ[j], vecJ[k]) - (1 if j==k else 0)) == 0
        expected = c2 if j==k else 0
        assert sp.simplify(tr_proj(vecJ[j], vecI[k]) - expected) == 0
print("Cross Gram between blocks = c^2 I_r with c^2 =", c2)
print("Coherence bound c^2 = 1/(2r) exactly holds for r =", r)

# V_I M^T u = c^2 u, not in W_I when u=e_2
# Here V_I=I_4, M=c^2 I_4.
v_cross = sp.Matrix([c2*ui for ui in u])
M_with_cross = W.row_join(v_cross)
print("rank([W_I | c^2 e_2]) =", M_with_cross.rank())
assert M_with_cross.rank() == 4

print("\n== 2. Fixed-point scaling min_M max(M, sqrt(ceil(N/M))) ==")
def fixed_value(N):
    best = None
    bestM = None
    for M in range(1, N+1):
        k = (N + M - 1)//M
        val = max(M, math.sqrt(k))
        if best is None or val < best:
            best, bestM = val, M
    return best, bestM

for N in [10**3, 10**4, 10**5, 10**6]:
    val, M = fixed_value(N)
    n13 = N**(1/3)
    print(f"N={N:>7}: best M={M:>5}, value={val:.6f}, N^(1/3)={n13:.6f}, ratio={val/n13:.6f}")
    assert 0.9 <= val/n13 <= 3.0

print("\n== 3. Conditional phase diagram ==")
def lam(alpha, gamma):
    return alpha/(2*alpha + 1 - gamma)

# M15 tradeoff alpha + gamma = 1 -> 1/3 (unless alpha=0)
for alpha in [sp.Rational(1,3), sp.Rational(2,5), sp.Rational(1,2)]:
    gamma = 1-alpha
    val = sp.simplify(lam(alpha, gamma))
    print(f"alpha={alpha}, gamma={gamma}: lambda={val}")
    assert val == sp.Rational(1,3)

# Parameter-optimal curve 2alpha + gamma = 1 -> 1/4
for alpha in [sp.Rational(1,4), sp.Rational(1,3), sp.Rational(2,5)]:
    gamma = 1 - 2*alpha
    val = sp.simplify(lam(alpha, gamma))
    print(f"2alpha+gamma=1: alpha={alpha}, gamma={gamma}: lambda={val}")
    assert val == sp.Rational(1,4)

# Region to beat 1/3 and satisfy parameter lower bound exists:
# e.g. alpha=2/5, gamma=1/5: sum=3/5<1, 2alpha+gamma=1
alpha = sp.Rational(2,5); gamma = sp.Rational(1,5)
val = sp.simplify(lam(alpha, gamma))
print(f"Example beating 1/3: alpha={alpha}, gamma={gamma}, lambda={val}")
assert alpha+gamma < 1 and 2*alpha+gamma >= 1 and val < sp.Rational(1,3)

print("\nAll checks passed.")
