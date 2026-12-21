#!/usr/bin/env python3
"""Exact arithmetic checks for m113-order5-rank-one-thirty-two.md."""
import sympy as sp

h = sp.symbols("h")
rows = {}
for m in range(2, 9):
    series = sp.series((1 + h)**(m + 1) / (1 + 4*h), h, 0, m + 1).removeO()
    chi = sp.expand(4 * series.coeff(h, m - 1))
    total_betti = chi if m % 2 else 2*m - chi
    assert total_betti.is_integer and total_betti % 2 == 0
    rows[m] = (chi, total_betti, total_betti // 2)

assert rows[2] == (-4, 8, 4)
assert rows[3] == (24, 24, 12)
assert rows[4] == (-56, 64, 32)
# Independent direct expansion in the order-5 case.
c3 = sp.expand(10 - 10*4 + 5*4**2 - 4**3)
assert c3 == -14 and 4*c3 == rows[4][0]
assert 4 - rows[4][0] == 60
assert (3**5 - 1)//2 == 121

for m, (chi, betti, bound) in rows.items():
    print(f"m={m}: chi={chi}, total_Betti={betti}, order-{m+1} bound={bound}")
print("order-5: chi=-56, b3=60, Smith component bound=64/2=32")
print("general-polygon comparison C(5,1)=(3^5-1)/2=121")
print("All exact arithmetic checks passed.")
