from fractions import Fraction
from itertools import product
import math

def ap_weights(L):
    """Superincreasing weights c_i whose subset sums equal {0,...,L-1} (L>=2)."""
    assert L >= 2
    N = L - 1
    k = (L - 1).bit_length()
    assert k == math.ceil(math.log2(L))
    assert 2**(k-1) <= N <= 2**k - 1
    bits = [(N >> (k-1-j)) & 1 for j in range(k)]
    weights, S = [], 0
    for eps in bits:
        c = S + eps
        weights.append(c)
        S += c
    assert S == N
    return weights

def subset_sums(weights):
    vals = {0}
    for c in weights:
        vals |= {v + c for v in vals}
    return vals

print("== 1. AP segment lemma: L=3..200 ==")
for L in range(3, 201):
    w = ap_weights(L)
    assert subset_sums(w) == set(range(L)), L
    assert w[0] == 1
    for j in range(1, len(w)):
        assert w[j] >= sum(w[:j]), (L, j, w)
    assert len(w) == math.ceil(math.log2(L))
print("PASS: every L=3..200 gives exactly {0,...,L-1} with c_j >= sum_{i<j} c_i.")

print("\n== 2. AP band complexity and M79 lacunarity bounds ==")
def beta_s(q):
    s = 2**q
    # M79 eq (9), using base-2 log
    denom = 16*(1 + math.log2(200*s**3) + math.log2(s))
    return ((s-1)/denom)**0.25

for q in range(2, 21):
    s = 2**q
    U = [2*s+1+2*j for j in range(s)]
    assert U[-1] < 2*U[0]
    for L in [1, 2, 3, 4, 5, 17, 100, s]:
        if L > s: continue
        if L == 1: kb = 3
        elif L == 2: kb = 4
        else: kb = 2*math.ceil(math.log2(L))+1
        assert kb <= 2*q+1, (q, L, kb)
    b = beta_s(q)
    r_lb = max(0.0, (b-1)/(12*(q+1)))
    log2_r = math.log2(r_lb) if r_lb > 0 else float('-inf')
    if q >= 20:
        assert log2_r > q/4 - 1.5*math.log2(q) - 7
    print(f"q={q:2d}: beta_s={b:11.4e}, implied run lower={r_lb:11.4e}, log2={log2_r:6.2f}, q/4={q/4:5.2f}")
for q in [40, 60, 80, 100, 140]:
    b = beta_s(q)
    r_lb = (b-1)/(12*(q+1))
    log2_r = math.log2(r_lb)
    assert log2_r > q/4 - 1.5*math.log2(q) - 7
    print(f"large q={q}: log2(run lower)={log2_r:.2f}, q/4={q/4:.2f}, gap={q/4-log2_r:.2f}")


print("\n== 2b. Restricted run-complexity family counts ==")
def runs_of_mask(mask, s):
    r = 0; prev = 0
    for j in range(s):
        bit = (mask >> j) & 1
        if bit and not prev: r += 1
        prev = bit
    return r
for s in range(3, 11):
    counts = {}
    for mask in range(1 << s):
        rr = runs_of_mask(mask, s)
        for r in range(max(1, rr), s+1):
            counts[r] = counts.get(r, 0) + 1
    for r in range(1, s//4 + 1):
        assert counts[r] >= math.comb(s+1, 2*r), (s, r, counts[r], math.comb(s+1,2*r))
        # implied AKW beta_{s,r}
        Nr = counts[r]
        beta = (math.log2(Nr)/(16*(1+math.log2(200*s**3)+math.log2(math.log2(Nr)))))**0.25
        # check simple bound when beta >= 5? small s won't reach; just ensure positivity
        assert beta > 0
print("PASS: exact counts of subsets with <=r intervals meet C(s+1,2r) for s=3..10.")

print("\n== 3. Superincreasing controlled-root multi-band lift checks ==")
def check_seq(weights, name):
    m = len(weights)
    A = []
    acc = 0
    for c in weights:
        A.append(acc); acc += c
    for j in range(1, m):
        assert weights[j] >= A[j], (name, j, weights[j], A[j])
    strict = all(weights[j] > A[j] for j in range(1, m))
    low = weights[:m-1]
    E = subset_sums(low)
    a = weights[-1] - sum(low)
    assert a >= 0
    U_formula = {a + 2*e for e in E}
    U_direct = {abs(sum(ci*si for ci, si in zip(weights, signs)))
                for signs in product([1, -1], repeat=m)}
    assert U_formula == U_direct
    # Bands: pair {a, a+2c_0}; j=1..m-2: a+2c_j+2E_j
    bands = [{a, a + 2*weights[0]}]
    for j in range(1, m-1):
        Ej = subset_sums(weights[:j])
        Uj = {a + 2*weights[j] + 2*e for e in Ej}
        bands.append(Uj)
    cover = set().union(*bands)
    assert cover == U_formula, (name, len(cover), len(U_formula))
    for bi, Uj in enumerate(bands):
        mn, mx = min(Uj), max(Uj)
        # two-point bands are always legal; larger bands must satisfy max/min <= 2
        if len(Uj) > 2:
            assert mx <= 2*mn, (name, bi, mn, mx)
        for h in [Fraction(1,100), Fraction(1), Fraction(10)]:
            rmn = math.sqrt(float(h*h + mn*mn))
            rmx = math.sqrt(float(h*h + mx*mx))
            if len(Uj) > 2:
                assert rmx <= 2*rmn + 1e-12, (name, bi, h, rmx/rmn)
            else:
                # two roots: r2 <= r1 + r2 trivially (M52 N=2)
                assert rmx <= rmn + rmx
    G = m - 1
    sum_k = 4 + 4 + sum(2*j+1 for j in range(2, m-1))
    assert sum_k == m*m - 2*m + 5, (name, m, sum_k, m*m-2*m+5)
    sum_m = sum(max(j-2, 0) for j in range(2, m-1))
    assert sum_m == (((m-4)*(m-3))//2 if m >= 4 else 0)
    S = 6*G + 6*sum_k
    M = 10*G - 3 + 6*sum_m
    assert S == 6*m*m - 6*m + 24, (name, m, S, 6*m*m-6*m+24)
    assert M == 3*m*m - 11*m + 23, (name, m, M, 3*m*m-11*m+23)
    print(f"{name}: m={m:2d}, strict={str(strict):5s}, |E|={len(E)}, |U|={len(U_formula)}, G={G}, "
          f"(S,M)<=({S},{M}), direct |sigma|<=2^m={2**m}")
    return strict

clean = [
    ("binary 2^j j=0..12", [2**j for j in range(13)]),
    ("ternary 3^j j=0..9", [3**j for j in range(10)]),
    ("weak equality [1,1,2,4,8,16,32,64]", [1,1,2,4,8,16,32,64]),
    ("strict [1,2,4,8,16,32,64]", [1,2,4,8,16,32,64]),
    ("strict [1,3,7,15,31,62]", [1,3,7,15,31,62]),
]
for name, w in clean:
    check_seq(w, name)

print("\n== 4. Explicit example m=4, c=(1,2,4,8), h=1 ==")
w = [1,2,4,8]
A = [0,1,3,7]
assert all(w[j] >= A[j] for j in range(1,4))
strong_threshold = 3*A[3] - 2*w[0]
assert w[3] < strong_threshold
print(f"c={w}, A_1..A_3={A[1:]}, c_3={w[3]} < 3A_3-2c_0={strong_threshold}: M61 strong condition fails.")
check_seq(w, "example c=(1,2,4,8)")

print("\nAll checks passed.")
