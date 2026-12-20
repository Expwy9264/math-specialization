"""Exact checks for the two-block Hamming-slice reduction.

For n=2m and L(x)=sum_{i<=m} x_i + (1+delta) sum_{i>m} x_i,
we verify that on the layer |x|=m the pair a=m+delta*k, b=m+delta*(k+1)
is an adjacent pair of values of L on the full Boolean cube, that
Q_k=(L-a)(L-b) is nonnegative on the cube, and that the embedding
y -> (1-y, y) identifies Q_k|_{|x|=m} with delta^2 (|y|-k)(|y|-k-1).
All arithmetic is over Fractions.
"""
from fractions import Fraction
from itertools import product

def check(m, k):
    n = 2*m
    delta = Fraction(1, 2*m+2)
    # enumerate cube, store (L value, j_B, |x|)
    vals = []
    qvals = {}
    zeros = []
    for bits in product((0,1), repeat=n):
        r = sum(bits)
        j = sum(bits[m:])
        L = Fraction(r) + delta*j
        vals.append(L)
    distinct = sorted(set(vals))
    a = Fraction(m) + delta*k
    b = Fraction(m) + delta*(k+1)
    assert a in distinct and b in distinct
    ia = distinct.index(a)
    assert distinct[ia+1] == b, (m,k,distinct[ia:ia+2])
    # Check Q>=0 and zeros exactly where predicted
    for bits in product((0,1), repeat=n):
        r = sum(bits); j = sum(bits[m:])
        L = Fraction(r) + delta*j
        Q = (L-a)*(L-b)
        assert Q >= 0
        if Q == 0:
            assert r == m and j in (k,k+1)
            zeros.append(bits)
    # Count zeros: C(m,k)*C(m,m-k)+C(m,k+1)*C(m,m-k-1)
    from math import comb
    expected = comb(m,k)*comb(m,m-k) + comb(m,k+1)*comb(m,m-k-1)
    assert len(zeros) == expected
    # Embedding y -> (1-y,y)
    for y in product((0,1), repeat=m):
        x = tuple(1-t for t in y) + y
        assert sum(x) == m
        j = sum(y)
        L = Fraction(m) + delta*j
        Q = (L-a)*(L-b)
        f = Fraction((j-k)*(j-k-1))
        assert Q == delta*delta*f
    return delta, len(distinct), len(zeros)

if __name__ == '__main__':
    for m in range(4, 9):
        for k in {1, max(1,m//2), m-2}:
            if 1 <= k <= m-2:
                d, t, z = check(m,k)
                print(f'PASS m={m} n={2*m} k={k} delta={d} distinct_values={t} zeros={z}')
