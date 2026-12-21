#!/usr/bin/env python3
"""Exact arithmetic checks for the M96-projective-polar recursion envelope."""
from fractions import Fraction
from functools import lru_cache
import random


def mu(k: int) -> int:
    assert k >= 3
    return (k + 3) // 2


def T(s: int) -> int:
    return s * (s + 1) // 2


def polar(s: int, m: int) -> tuple[int, int]:
    return s, T(s) - m - 3


def add_point(s: int, m: int) -> tuple[int, int]:
    # Polar, append one scalar, polar again.
    sp, mp = polar(s, m)
    assert sp == s
    return polar(sp + 1, mp)


def projective_det(x: tuple[Fraction, Fraction], y: tuple[Fraction, Fraction]) -> Fraction:
    return x[0] * y[1] - y[0] * x[1]


def cross_ratio(points: tuple[tuple[Fraction, Fraction], ...]) -> Fraction:
    x1, x2, x3, x4 = points
    return (projective_det(x1, x3) * projective_det(x2, x4)
            / (projective_det(x1, x4) * projective_det(x2, x3)))


def mobius_image(x: tuple[Fraction, Fraction], matrix: tuple[int, int, int, int]) -> tuple[Fraction, Fraction]:
    a, b, c, d = matrix
    u, v = x
    return a * u + b * v, c * u + d * v


@lru_cache(None)
def partitions_at_least_three(n: int, minimum: int = 3) -> tuple[tuple[int, ...], ...]:
    if n == 0:
        return ((),)
    ans = []
    for first in range(minimum, n + 1):
        for tail in partitions_at_least_three(n - first, first):
            ans.append((first,) + tail)
    return tuple(ans)


def main() -> None:
    # mu identities and the dense-core closed form.
    for t in range(3, 301):
        assert mu(t) == (t + 1) // 2 + 1  # ceil(t/2)+1
        values = {}
        for u in range(3, t + 1):
            q = t - u
            direct = mu(u) + q
            closed = t - u // 2 + 1
            assert direct == closed, (t, u, direct, closed)
            values[u] = direct
        best = min(values.values())
        assert best == mu(t)
        expected_minimizers = {t}
        if t % 2 == 1 and t - 1 >= 3:
            expected_minimizers.add(t - 1)
        assert {u for u, value in values.items() if value == best} == expected_minimizers

    # Point-addition recurrence, its closed auxiliary formula, and polar involution.
    for u in range(3, 40):
        s0 = mu(u)
        for m0 in range(0, T(s0) - 2):  # 0 <= m0 <= T(s0)-3
            assert polar(*polar(s0, m0)) == (s0, m0)
            s, m = s0, m0
            for q in range(0, 101):
                assert s == s0 + q
                assert m == m0 + q * (s0 + 1) + q * (q - 1) // 2
                s, m = add_point(s, m)

    # Every multiway join of recursive pieces is strictly worse than one M96 leaf.
    join_cases = 0
    for t in range(3, 61):
        for parts in partitions_at_least_three(t):
            if len(parts) < 2:
                continue
            recursive_join_order_lower_bound = sum(mu(k) for k in parts) + len(parts)
            assert recursive_join_order_lower_bound > mu(t), (t, parts)
            # This is the exact rational estimate displayed in the proof.
            estimate = Fraction(t, 2) + 2 * len(parts)
            assert estimate > Fraction(t + 3, 2)
            join_cases += 1

    # Homogeneous cross ratio for R_4 = {1,0,-1,infinity}, and Möbius invariance.
    r4 = ((Fraction(1), Fraction(1)), (Fraction(0), Fraction(1)),
          (Fraction(-1), Fraction(1)), (Fraction(1), Fraction(0)))
    assert cross_ratio(r4) == 2
    rng = random.Random(9604)
    invariance_cases = 0
    for _ in range(1000):
        a, b, c, d = (rng.randint(-5, 5) for _ in range(4))
        delta = a * d - b * c
        if delta == 0:
            continue
        matrix = a, b, c, d
        image = tuple(mobius_image(x, matrix) for x in r4)
        for i, j in ((0, 2), (1, 3), (0, 3), (1, 2)):
            assert projective_det(image[i], image[j]) == delta * projective_det(r4[i], r4[j])
        assert cross_ratio(image) == 2
        invariance_cases += 1
    assert invariance_cases >= 100

    print("PASS: dense-core order formula for 3 <= u <= t <= 300")
    print("PASS: exact point-addition and auxiliary recurrences (q <= 100)")
    print(f"PASS: {join_cases} multiway join partitions through t = 60")
    print("PASS: double-polar auxiliary involution")
    print(f"PASS: R4 cross ratio and {invariance_cases} exact Möbius invariance cases")


if __name__ == "__main__":
    main()
