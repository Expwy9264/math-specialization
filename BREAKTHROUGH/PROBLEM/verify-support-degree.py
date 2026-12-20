#!/usr/bin/env python3
"""
Exact checks for the direction-A note.

1. Compute delta(m,n,r) (algebraic degree of SDP, NRS/Hiep formula) exactly
   by evaluating the alternating subset formula at lambda_i=i.
2. Compare with the elementary chart bound B(n)=3^{n+C(n+1,2)}.
3. Print numerical data only; the inequalities in proof.md are proved in the text.
"""
from delta_sdp import delta
from math import comb, log2

def max_delta(n):
    S = comb(n + 1, 2)
    best = (0, None)
    for m in range(1, S):
        for r in range(1, n):
            if m >= comb(n - r + 1, 2) and S - m >= comb(r + 1, 2):
                d = delta(m, n, r)
                if d > best[0]:
                    best = (d, (m, r))
    return best

print("Exact algebraic degrees delta(m,n,r) (Hiep/NRS formula), n=3..10")
for n in range(3, 11):
    d, arg = max_delta(n)
    if arg is None:
        continue
    chart_log2 = (n + comb(n + 1, 2)) * log2(3)
    S = n + 1
    kk = n // 2 + 1
    Ms = S * kk - kk * (kk - 1) // 2
    rank_log2 = Ms * log2(3) + (S + 2)
    print(f"n={n:2d}: max delta = {d}, at (m,r)={arg}; "
          f"log2(delta)={log2(d):.4f}; rank-sensitive log2 bound={rank_log2:.4f}; "
          f"elementary chart log2 bound={chart_log2:.4f}")

# Check the two elementary identities used in the proof.
for n in range(3, 31):
    sp = n * (n + 1) // 2
    # identity d_rho + d_q = s_s + rho*q
    for rho in range(n + 1):
        q = n - rho
        drho = rho * n - rho * (rho - 1) // 2
        dq = q * n - q * (q - 1) // 2
        assert drho + dq == sp + rho * q
        assert 0 <= drho <= sp
    # binomial/multihom sum: sum_{|I|=rho} 2^rho = 3^n
    assert sum(comb(n, rho) * (2 ** rho) for rho in range(n + 1)) == 3 ** n

print("All elementary constants checked up to n=30.")
