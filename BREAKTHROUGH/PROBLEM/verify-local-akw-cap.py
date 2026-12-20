#!/usr/bin/env python3
"""Numerical sanity check for B-local-AKW-cap.md (not a proof).

H_n is the real dimension of n-qubit <=5-local Hermitian space.
For M79 pool size s=2^q and n=q+2 qubits, the local coefficient-box
log-count at separation scale is O(H_n log s)=O(q^6), whereas the
M79 family size has log-count s=2^q.  Eventually q^6 << 2^q.
"""
from math import comb, log2

def H(n: int) -> int:
    return sum(comb(n, j) * 3**j for j in range(0, min(5, n) + 1))

print("n, H_n, H_n^(1/4)")
for n in (10, 20, 50, 100):
    h = H(n)
    print(f"{n:4d} {h:16d} {h**0.25:14.4f}")

print("\nq  s=2^q        n=q+2  generous log2(capacity)  s (log2 M79 family)")
for q in (30, 40, 50, 60, 80, 100):
    s = 1 << q
    n = q + 2
    h = H(n)
    # Generous bound L=10q (actual L=O(q)), capacity <= exp(H_n * L).
    L = 10 * q
    log2_cap = h * L / log2(2.718281828459045)
    print(f"{q:3d} {s:12d} {n:5d} {log2_cap:24.1f} {s:20d}")
