#!/usr/bin/env python3
"""Exact integer checks for rank-profile-betti.md (no external packages)."""
from math import comb


def chi(m: int) -> int:
    assert m >= 2
    return 4 * sum((-4) ** (m - 1 - j) * comb(m + 1, j)
                   for j in range(m))


def betti(m: int) -> int:
    value = chi(m)
    return value if m % 2 else 2 * m - value


def N(q: int) -> int:
    """Half the total Betti number of a smooth quartic in CP^(q-1)."""
    assert q >= 3
    value = betti(q - 1)
    assert value % 2 == 0
    return value // 2


def C(s: int, k: int) -> int:
    assert 0 <= k <= s - 2
    if k == 0:
        return 0
    product = 1
    for j in range(s - k + 1, s + 1):
        factor = 3**j + 1
        assert factor % 2 == 0
        product *= factor // 2
    return product - 1


def m80(s: int) -> int:
    return min(C(s, k) + C(s, s - k - 2) for k in range(s - 1))


def new(s: int) -> tuple[int, int, list[int]]:
    values = [N(s * r) + C(s, s - r - 2) for r in range(1, s - 1)]
    best = min(values)
    return best, values.index(best) + 1, values


# M115's reference values and the order-5 calculations in the proof.
assert [N(q) for q in range(3, 9)] == [4, 12, 32, 94, 276, 824]
assert N(5) == 32
assert N(10) == 7386
assert N(15) == 1793620
assert C(5, 1) == 121
assert C(5, 2) == 5001
order5 = [N(5 * r) + C(5, 5 - r - 2) for r in range(1, 4)]
assert order5 == [5033, 7507, 1793620]
assert min(order5) == 5033
assert m80(5) == 5122
assert 5122 - 5033 == 89 == C(5, 1) - N(5)
assert 5033 < 5122 < 2**15 == 32768

print("order-5 thresholds (r=1,2,3):", order5)
print("new best =", min(order5), "; M80 =", m80(5),
      "; improvement =", m80(5) - min(order5), "; M4 =", 2**15)
print("\ns   r_best   new_bound       M80_bound       M4_bound")
for s in range(3, 11):
    best, r_best, _ = new(s)
    print(f"{s:<3} {r_best:^7} {best:<15} {m80(s):<15} {2**(s*(s+1)//2)}")
print("\nAll exact arithmetic assertions passed.")
