#!/usr/bin/env python3
"""Numerical/symbolic checks for Direction G audit.

All checks are elementary and reproducible; they do NOT replace proofs in audit.md.
"""
import math
from fractions import Fraction
import itertools


def cross_ratio(a, b, c, d):
    # CR(a,b;c,d) = ((c-a)/(c-b))*((d-b)/(d-a)), extended by limit if needed
    return ((c - a) * (d - b)) / ((c - b) * (d - a))


def regular_polygon_tangent_points(N, shift=0.123):
    # stereographic/tan half-angle coordinates of regular N-gon
    return [math.tan((shift + 2.0 * math.pi * k / N) / 2.0) for k in range(N)]


def main():
    # 1) Cross-ratio obstruction: arithmetic progression vs regular N-gon.
    cr_arith = cross_ratio(Fraction(0), Fraction(1), Fraction(2), Fraction(3))
    assert cr_arith == Fraction(4, 3)
    print("CR(0,1;2,3) =", cr_arith)

    # Four consecutive regular N-gon vertices (N=4,5,6,8) have different cross ratios.
    for N in [4, 5, 6, 8, 12]:
        pts = regular_polygon_tangent_points(N)
        val = cross_ratio(pts[0], pts[1], pts[2], pts[3])
        print(f"regular N={N}: CR four consecutive = {val:.8f}")
        assert abs(val - 4.0 / 3.0) > 1e-6
    print("Cross-ratio mismatch verified (t=4 arithmetic vs regular).")

    # 2) No nontrivial affine symmetry for {0,1,2,4}.
    pts = [0, 1, 2, 4]
    gaps = [pts[i + 1] - pts[i] for i in range(len(pts) - 1)]
    print("gaps of {0,1,2,4}:", gaps, "reversed:", gaps[::-1])
    assert gaps != gaps[::-1]  # no reflection x -> c-x preserving the set
    # translation symmetry is impossible for a finite nonempty set with >1 point
    print("No nonidentity affine symmetry for {0,1,2,4}.")

    # 3) Q-span dimension of subset sums of Q-linearly independent weights.
    # Represent subset sum by its 0/1 indicator vector in Q^n; span is Q^n of dim n.
    for n in [3, 4, 5]:
        vecs = []
        for mask in range(1 << n):
            vecs.append([Fraction((mask >> i) & 1) for i in range(n)])
        # row rank over Q via exact Gaussian elimination
        M = [row[:] for row in vecs]
        rank = 0
        col = 0
        while M and col < n:
            piv = next((r for r in range(rank, len(M)) if M[r][col] != 0), None)
            if piv is None:
                col += 1
                continue
            M[rank], M[piv] = M[piv], M[rank]
            pv = M[rank][col]
            M[rank] = [x / pv for x in M[rank]]
            for r in range(len(M)):
                if r != rank and M[r][col] != 0:
                    fac = M[r][col]
                    M[r] = [M[r][j] - fac * M[rank][j] for j in range(n)]
            rank += 1
            col += 1
        assert rank == n
        print(f"n={n}: Q-span dimension of all subset sums = {rank} (>2 for n>=3)")
    print("Subset sums of independent weights cannot lie in an affine arithmetic progression (Q-span dim <=2).")

    # 4) Constants in general polygon PSD-rank bounds (in units sqrt(log_2 N)).
    c_M4 = math.sqrt(2.0)
    c_Bhardwaj = math.sqrt(2.0 / math.log2(3.0))
    c_M80 = math.sqrt(8.0 / (3.0 * math.log2(3.0)))
    print(f"M4 constant sqrt(2) = {c_M4:.10f}")
    print(f"Bhardwaj Theorem 1.1+Prop 2.3 constant = {c_Bhardwaj:.10f}")
    print(f"M80 balanced constant = {c_M80:.10f}")
    assert c_Bhardwaj < c_M80 < c_M4
    for s in [3, 4, 5, 6, 10, 20, 50]:
        T = s * (s + 1) // 2
        log2_M4 = float(T)
        # This is only M80's displayed leading term, not its full O(s) upper bound.
        log2_M80_leading = (3.0 / 8.0) * math.log2(3.0) * s * s
        print(f"s={s:2d}: M4 log2 bound = {log2_M4:8.3f}; "
              f"M80 s^2 leading term = {log2_M80_leading:8.3f}")
    print("Asymptotically, M80 improves on Bhardwaj's 1.1233 but not M4's 1.4142.")
    print("No finite-s comparison is made by dropping M80's O(s) term.")

    # 5) FSP16 real lift order 4d log2(N/d) for d=1 is O(log N), not t^{1/3} universal.
    # Just illustrate size at N=2^m.
    for m in [8, 16, 32]:
        N = 1 << m
        print(f"regular N=2^{m}: FSP16 real lift bound 4 log2 N = {4*m}")
    print("Done.")


if __name__ == "__main__":
    main()
