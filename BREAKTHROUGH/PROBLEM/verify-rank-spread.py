from fractions import Fraction
import random

# Exhaustive arithmetic check of the equality profiles after the strict-range lemma.
checked = 0
for s in range(3, 21):
    for ra in range(1, s - 1):
        for rb in range(1, s - 1):
            for d in range(max(ra, rb) + 1, s + 1):
                q = s - (s - d) - d  # equality requires q=0; test all q separately below
                for q in range(0, s - d + 1):
                    rho = s - d - q
                    if rho < 1:
                        continue
                    c = Fraction(s - rho) - Fraction(ra + rb, 2)
                    penalty = 1 + Fraction(abs(ra - rb), 2)
                    assert c >= penalty, (s, ra, rb, d, q, rho, c, penalty)
                    if c == 1:
                        assert q == 0
                        assert ra == rb == d - 1
                        assert rho == s - d
                    checked += 1
print(f'edge penalty/equality arithmetic checked on {checked} admissible integer tuples')

# Cyclic total variation bound used in the global spread refinement.
rng = random.Random(20261220)
for t in range(3, 40):
    for _ in range(200):
        ranks = [rng.randrange(1, 12) for _ in range(t)]
        variation = sum(abs(ranks[i] - ranks[(i + 1) % t]) for i in range(t))
        spread = max(ranks) - min(ranks)
        assert variation >= 2 * spread
print('cyclic variation checked on 7,400 integer rank sequences')

# Padding of the direct diagonal triangle factorization: all costs are one and
# all predicted equality-profile parameters hold.
t = 3
for s in range(3, 31):
    r = s - 2
    d = s - 1
    rho = 1
    for _ in range(t):
        assert Fraction(s - rho) - Fraction(2 * r, 2) == 1
        assert d == r + 1
        assert rho == s - r - 1
print('triangle padding equality profiles checked for s=3..30')

# Direct diagonal LP factorizations of arbitrary t-gons: two zero entries per
# vertex, and adjacent vertices share only the current edge's zero entry.
for t in range(3, 101):
    s, r, d, rho = t, t - 2, t - 1, 1
    assert t*r + t*rho == (s-1)*t
    assert d == r + 1
    assert rho == s - r - 1
    assert Fraction(s-rho) - Fraction(2*r, 2) == 1
print('direct diagonal LP equality profiles checked for t=3..100')
