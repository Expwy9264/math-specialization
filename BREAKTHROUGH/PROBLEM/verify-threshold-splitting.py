#!/usr/bin/env python3
"""Exact arithmetic checks for the finite bounds in 80-high-rank-threshold-splitting.md."""


def C(s: int, k: int) -> int:
    if k == 0:
        return 0
    ans = 1
    for j in range(s - k + 1, s + 1):
        ans *= (3**j + 1) // 2
    return ans - 1


def triangular_sum(s: int, k: int) -> int:
    return sum(range(s - k + 1, s + 1))


def new_bound(s: int) -> int:
    return min(C(s, k) + C(s, s - k - 2) for k in range(s - 1))


for s in range(3, 31):
    assert C(s, 0) == 0
    for k in range(s - 1):
        ell = s - k - 2
        assert 0 <= ell <= s - 2
        old = C(s, s - 2)
        new = C(s, k) + C(s, ell)
        assert new <= old
        assert triangular_sum(s, k) == s * k - k * (k - 1) // 2
    balanced = C(s, (s - 2) // 2) + C(s, s - 2 - (s - 2) // 2)
    print(f"s={s:2d}: old={C(s, s-2)}, new={new_bound(s)}, balanced={balanced}")
