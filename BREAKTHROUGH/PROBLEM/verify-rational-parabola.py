import math
from fractions import Fraction
from math import comb, log

ok=True
for t in range(3,201):
    s=t*t
    # 1. separation identity and distance bound
    for u in range(1,min(s,60)+1):
        for v in range(max(1,u-3),min(s,u+3)+1):
            # ell_u(p_v)=2uv-v^2-u^2+1
            val=2*u*v-v*v-u*u+1
            assert val==1-(v-u)**2
        # distance bound: 4u^2+1 <= 9 t^4
        assert 4*u*u+1 <= 9*t**4
    # 2. radius bound for lambda up to s
    for lam in [1,2,s//2,s]:
        assert lam*math.sqrt(1+lam*lam) <= 2*t**4 + 1e-9
    assert Fraction(2*(2*t**4),1)/Fraction(1,3*t**2) == 12*t**6
    # 3. binomial bound
    assert comb(s,t) >= t**t
    # 4. denominator chain
    N=comb(s,t)
    lhs=16*(1+math.log(12*t**6)+math.log(math.log(N)))
    rhs=170*math.log(t)
    if lhs > rhs:
        print('FAIL denom at t',t,lhs,rhs); ok=False; break
# almost-all reverse ratio check for 3<=t<=200
for t in range(3,1001):
    N=comb(t*t,t); logN=math.log(N)
    D=16*(1+math.log(12*t**6)+math.log(logN))
    assert D*(t/170) <= 0.75*logN + 1e-9, (t,D*(t/170),0.75*logN)
print('all checks passed' if ok else 'failed')
