import sympy as sp


def kron_diag(*blocks):
    return sp.diag(*blocks)


def base_factors():
    # Triangle vertices v1=(0,0), v2=(1,0), v3=(0,1), in cyclic order.
    # Edge slacks (rows): y, 1-x-y, x.
    ell = sp.Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    U = [sp.diag(*ell[:, i]) for i in range(3)]
    W = [sp.diag(*[int(j == k) for k in range(3)]) for j in range(3)]
    return ell, U, W


def check_pairings(U, W, ell):
    s = U[0].rows
    assert all(X.shape == (s, s) for X in U + W)
    got = sp.Matrix(3, 3, lambda j, i: sp.trace(U[i] * W[j]))
    assert got == ell, (got, ell)
    assert all(X == X.T for X in U + W)
    # All test matrices are diagonal, so these are exact PSD and rank checks.
    assert all(all(x >= 0 for x in X.diagonal()) for X in U + W)
    ranks = [sum(x != 0 for x in X.diagonal()) for X in U + W]
    return ranks


ell, U0, W0 = base_factors()
assert check_pairings(U0, W0, ell) == [1] * 6

for s in range(3, 16):
    p = s - 3
    U = [kron_diag(X, sp.eye(p)) for X in U0]
    W = [kron_diag(Y, sp.zeros(p)) for Y in W0]
    ranks = check_pairings(U, W, ell)
    assert ranks == [s - 2] * 3 + [1] * 3
    assert sum(ranks) == (s - 1) * 3
    defects = sum(s - 2 - r for r in ranks)
    assert defects == (s - 3) * 3
    if s >= 4:
        assert sum(r <= s - 3 for r in ranks) == 3
    costs = [s - 1 - (s - 2) for _ in range(3)]
    assert costs == [1, 1, 1]
print('tight padded-triangle construction: exact for s=3,...,15')

for s in range(6, 16):
    p = s - 6
    U = [kron_diag(X, X, sp.eye(p)) for X in U0]
    W = [kron_diag(Y, Y, sp.zeros(p)) / 2 for Y in W0]
    ranks = check_pairings(U, W, ell)
    assert ranks == [s - 4] * 3 + [2] * 3
    assert min(ranks) >= 2
    assert sum(ranks) == (s - 2) * 3
    costs = [s - 2 - (s - 4) for _ in range(3)]
    assert costs == [2, 2, 2]
print('no-rank-one construction: exact for s=6,...,15')

# Arithmetic content of the low-cost lemma: c<1 forces an endpoint range
# to fill the endpoint range sum. This enumeration supplements, not replaces,
# the positivity contradiction in the written proof.
for s in range(3, 31):
    for rho in range(1, s - 1):
        for ra in range(1, s - 1):
            for rb in range(1, s - 1):
                for d in range(max(ra, rb), min(s - rho, ra + rb) + 1):
                    c2 = 2 * (s - rho) - ra - rb
                    if c2 < 2:
                        assert s - rho - d == 0
                        assert (d - ra) + (d - rb) <= 1
                        assert d == ra or d == rb
print('low-cost integer cases s=3,...,30: full-range endpoint confirmed')
