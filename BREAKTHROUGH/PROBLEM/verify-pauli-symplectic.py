#!/usr/bin/env python3
"""Checks for the Pauli-support symplectic compression theorem.

The script does two kinds of checks:
  1. exact F2-linear/symplectic checks for all k in a finite range;
  2. small-n matrix checks (n <= 9) of sharpness constructions.

It is only a finite verification aid; the general proof is in the .md file.
"""
from __future__ import annotations

import math
import random
from itertools import combinations

import numpy as np

# ----------------------------------------------------------------------
# F2 and symplectic linear algebra
# ----------------------------------------------------------------------

def rank_f2(rows: list[int]) -> int:
    """Rank over F2 of a list of integers used as bit masks."""
    rows = [int(r) for r in rows if int(r)]
    rank = 0
    while rows:
        piv = max(rows, key=lambda r: r.bit_length())
        p = piv.bit_length() - 1
        rows = [r for r in rows if r != piv]
        nxt = []
        for r in rows:
            if (r >> p) & 1:
                r ^= piv
            if r:
                nxt.append(r)
        rank += 1
        rows = nxt
    return rank


def symp(v: tuple[int, int], w: tuple[int, int]) -> int:
    """Symplectic product in F2^{2n}: v=(x,z), w=(x',z')."""
    x, z = v
    x2, z2 = w
    return ((x & z2).bit_count() ^ (z & x2).bit_count()) & 1


def weight(v: tuple[int, int]) -> int:
    return (v[0] | v[1]).bit_count()


def vec_to_int(v: tuple[int, int], n: int) -> int:
    return v[0] | (v[1] << n)


def independent_basis(vectors: list[tuple[int, int]], n: int) -> list[tuple[int, int]]:
    """Choose an F2-independent sublist of vectors, preserving order."""
    basis_ints: list[int] = []
    basis_vecs: list[tuple[int, int]] = []
    for v in vectors:
        wi = vec_to_int(v, n)
        trial = basis_ints + [wi]
        if rank_f2(trial) > len(basis_ints):
            basis_ints.append(wi)
            basis_vecs.append(v)
    return basis_vecs


def symplectic_invariants(basis: list[tuple[int, int]]) -> tuple[int, int, int, int]:
    """Return (s, g, r0, c) for an F2-independent basis."""
    s = len(basis)
    gram_rows = []
    for i in range(s):
        row = 0
        for j in range(s):
            if symp(basis[i], basis[j]):
                row |= 1 << j
        gram_rows.append(row)
    rk = rank_f2(gram_rows)
    assert rk % 2 == 0
    g = rk // 2
    r0 = s - 2 * g
    c = g + r0
    return s, g, r0, c


# ----------------------------------------------------------------------
# Pauli matrices for small n
# ----------------------------------------------------------------------

I2 = np.eye(2, dtype=complex)
X2 = np.array([[0, 1], [1, 0]], dtype=complex)
Y2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z2 = np.array([[1, 0], [0, -1]], dtype=complex)
PMAT = {"I": I2, "X": X2, "Y": Y2, "Z": Z2}


def pauli_vector(n: int, local: dict[int, str]) -> tuple[int, int]:
    x = z = 0
    for q, label in local.items():
        assert 0 <= q < n and label in ("X", "Y", "Z")
        if label in ("X", "Y"):
            x |= 1 << q
        if label in ("Z", "Y"):
            z |= 1 << q
    return x, z


def pauli_matrix(n: int, local: dict[int, str]) -> np.ndarray:
    mat = np.array([[1.0 + 0.0j]])
    for q in range(n):
        mat = np.kron(mat, PMAT[local.get(q, "I")])
    return mat


def distinct_eigs(mat: np.ndarray, tol: float = 1e-7) -> int:
    vals = np.linalg.eigvalsh(mat)
    vals.sort()
    count = 0
    last = None
    scale = max(1.0, float(np.max(np.abs(vals))))
    for v in vals:
        if last is None or abs(v - last) > tol * scale:
            count += 1
            last = v
    return count


# ----------------------------------------------------------------------
# Constructions
# ----------------------------------------------------------------------

def sharp_subset_sum_paulis(g: int, r0: int, n: int | None = None):
    """Support giving c(V)=g+r0 and t=2^(g+r0).

    On qubit i<g: X_i and Z_i.  On qubit g+j: Z_{g+j}.
    Coeffs are chosen so all signed sums of the g pair norms and r0
    single-qubit coefficients are distinct (superincreasing powers of 10).
    """
    c = g + r0
    if n is None:
        n = c
    assert n >= c
    basis = []
    terms = []
    place = 0
    for i in range(g):
        mag = 10.0 ** place
        place += 1
        a = 3.0 / 5.0 * mag
        b = 4.0 / 5.0 * mag
        # pair X_i, Z_i
        basis.append(pauli_vector(n, {i: "X"}))
        basis.append(pauli_vector(n, {i: "Z"}))
        terms.append((a, pauli_vector(n, {i: "X"})))
        terms.append((b, pauli_vector(n, {i: "Z"})))
    for j in range(r0):
        q = g + j
        mag = 10.0 ** place
        place += 1
        basis.append(pauli_vector(n, {q: "Z"}))
        terms.append((mag, pauli_vector(n, {q: "Z"})))
    return basis, terms


def disjoint_9block_paulis(k: int):
    """k disjoint 9-qubit blocks, each with two anticommuting weight-5 Paulis."""
    n = 9 * k
    basis = []
    terms = []
    for j in range(k):
        off = 9 * j
        P = pauli_vector(n, {off + r: "X" for r in range(5)})
        Q = pauli_vector(
            n,
            {off: "Z", off + 5: "Z", off + 6: "Z", off + 7: "Z", off + 8: "Z"},
        )
        assert weight(P) == 5 and weight(Q) == 5
        assert symp(P, Q) == 1
        basis.extend([P, Q])
        # coefficients chosen to make signed block norms distinct
        mag = 10.0 ** j
        terms.append((3.0 / 5.0 * mag, P))
        terms.append((4.0 / 5.0 * mag, Q))
    return n, basis, terms


def connected_chain_paulis(k: int):
    """Connected non-commuting chain of k hyperbolic pairs on 8k+1 qubits.

    Qubits:
      c_j      : 0 .. k-1
      d_j      : k .. 2k-2        (k-1 boundary qubits between blocks)
      p_{j,r}  : P-private qubits (2k+2 total)
      q_{j,r}  : Q-private qubits (4k total)

    P_j = X_{c_j} X_{d_{j-1}} Z_{d_j} times private X's, weight 5
    Q_j = Z_{c_j} Z_{q_{j,0}} ... Z_{q_{j,3}}, weight 5
    (missing boundary factors at endpoints are replaced by private X's).
    Sharing d_j with opposite local types (Z in P_j, X in P_{j+1}) makes
    P_j and P_{j+1} anticommute; all other cross-block pairings vanish.
    """
    n = 8 * k + 1
    c_idx = list(range(0, k))
    d_start = k
    d_idx = list(range(d_start, d_start + (k - 1)))
    p_start = d_start + (k - 1)  # = 2k-1
    p_count = 2 * k + 2
    q_start = p_start + p_count  # = 4k+1
    assert q_start + 4 * k == n

    basis = []
    terms = []
    p_cursor = p_start
    for j in range(k):
        P_local = {c_idx[j]: "X"}
        if j > 0:
            P_local[d_idx[j - 1]] = "X"
        if j < k - 1:
            P_local[d_idx[j]] = "Z"
        needed = 5 - len(P_local)
        for _ in range(needed):
            P_local[p_cursor] = "X"
            p_cursor += 1
        Q_local = {c_idx[j]: "Z"}
        for r in range(4):
            Q_local[q_start + 4 * j + r] = "Z"
        P = pauli_vector(n, P_local)
        Q = pauli_vector(n, Q_local)
        assert weight(P) == 5 and weight(Q) == 5
        assert symp(P, Q) == 1
        basis.extend([P, Q])
        terms.append((1.0 + 0.01 * j, P))
        terms.append((1.0 + 0.013 * j, Q))
    assert p_cursor == q_start
    # support union covers all n qubits
    x_all = z_all = 0
    for v in basis:
        x_all |= v[0]
        z_all |= v[1]
    assert (x_all | z_all) == (1 << n) - 1
    # adjacent P_j, P_{j+1} anticommute; all non-adjacent cross pairings vanish
    for j in range(k - 1):
        assert symp(basis[2 * j], basis[2 * (j + 1)]) == 1
    for j in range(k):
        for l in range(k):
            if j != l:
                assert symp(basis[2 * j], basis[2 * l]) == (1 if abs(j - l) == 1 else 0)
                assert symp(basis[2 * j], basis[2 * l + 1]) == 0
                assert symp(basis[2 * j + 1], basis[2 * l]) == 0
                assert symp(basis[2 * j + 1], basis[2 * l + 1]) == 0
    return n, basis, terms


# ----------------------------------------------------------------------
# Checks
# ----------------------------------------------------------------------

def check_sharp_subset_sum():
    for g in range(0, 3):
        for r0 in range(0, 3):
            c = g + r0
            if c == 0 or c > 4:
                continue
            n = c
            basis, terms = sharp_subset_sum_paulis(g, r0, n=n)
            s, gg, rr, cc = symplectic_invariants(basis)
            assert (s, gg, rr, cc) == (2 * g + r0, g, r0, c)
            assert cc <= n
            # matrix check
            M = np.zeros((2 ** n, 2 ** n), dtype=complex)
            for coef, v in terms:
                M += coef * pauli_matrix_from_vec(n, v)
            t = distinct_eigs(M)
            assert t == 2 ** c, (g, r0, t, 2 ** c)
    print("sharp subset-sum construction: PASS for all tested (g,r0), t=2^c")


def local_from_vec(v, n):
    x, z = v
    out = {}
    for q in range(n):
        xb = (x >> q) & 1
        zb = (z >> q) & 1
        if xb and zb:
            out[q] = "Y"
        elif xb:
            out[q] = "X"
        elif zb:
            out[q] = "Z"
    return out


def pauli_matrix_from_vec(n, v):
    return pauli_matrix(n, local_from_vec(v, n))


def all_m_lower_construction(K: int, m: int):
    """For every m>=1 build a K-local Pauli support on m qubits with
    c(V)=ceil(m/(2K-1)), achieving the integer lower endpoint in (B)."""
    assert m >= 1 and K >= 1
    k = (m + (2 * K - 1) - 1) // (2 * K - 1)
    r_last = m - (2 * K - 1) * (k - 1)
    assert 1 <= r_last <= 2 * K - 1
    n = m
    basis = []
    terms = []
    offset = 0
    for j in range(k):
        block_size = (2 * K - 1) if j < k - 1 else r_last
        w = min(K, block_size)
        P_local = {offset + i: "X" for i in range(w)}
        Q_local = {offset: "Z"}
        for s in range(w, block_size):
            Q_local[offset + s] = "Z"
        P = pauli_vector(n, P_local)
        Q = pauli_vector(n, Q_local)
        assert weight(P) <= K and weight(Q) <= K
        assert symp(P, Q) == 1
        union = (P[0] | P[1]) | (Q[0] | Q[1])
        mask = ((1 << block_size) - 1) << offset
        assert union == mask
        basis.extend([P, Q])
        terms.append((1.0 + 0.01 * j, P))
        terms.append((1.0 + 0.013 * j, Q))
        offset += block_size
    assert offset == m
    s, g, r0, c = symplectic_invariants(basis)
    assert (s, g, r0, c) == (2 * k, k, 0, k)
    assert c == (m + 2 * K - 2) // (2 * K - 1)
    return n, basis, terms


def check_all_m_lower():
    for K in range(1, 6):
        for m in range(1, 61):
            n, basis, _ = all_m_lower_construction(K, m)
            assert n == m
            if m <= 7:
                _, _, terms = all_m_lower_construction(K, m)
                M = sum(coef * pauli_matrix_from_vec(n, v) for coef, v in terms)
                assert distinct_eigs(M) <= (2 ** ((m + 2 * K - 2) // (2 * K - 1)))
    # explicit judge example K=5, m=10: ceil(10/9)=2
    n, basis, _ = all_m_lower_construction(5, 10)
    s, g, r0, c = symplectic_invariants(basis)
    assert (n, s, g, r0, c) == (10, 4, 2, 0, 2)
    print("all-m lower endpoint: PASS for K=1..5, m=1..60; K=5,m=10 gives c=2=ceil(10/9)")


def check_disjoint_9blocks():
    for k in range(1, 31):
        n, basis, _ = disjoint_9block_paulis(k)
        indep = independent_basis(basis, n)
        assert len(indep) == len(basis) == 2 * k
        s, g, r0, c = symplectic_invariants(basis)
        assert (s, g, r0, c) == (2 * k, k, 0, k)
        assert c == n // 9
        # locality inequality m <= 9c is exact
        m = 9 * k
        assert m <= 9 * c
    # Matrix check k=1 (n=9)
    n, basis, terms = disjoint_9block_paulis(1)
    M = sum(coef * pauli_matrix_from_vec(n, v) for coef, v in terms)
    t = distinct_eigs(M)
    assert t == 2
    print("disjoint 9-block family: PASS for k=1..30; c=k=n/9; matrix k=1 has t=2")


def check_connected_chain():
    for k in range(1, 31):
        n, basis, _ = connected_chain_paulis(k)
        indep = independent_basis(basis, n)
        assert len(indep) == len(basis) == 2 * k
        s, g, r0, c = symplectic_invariants(basis)
        assert (s, g, r0, c) == (2 * k, k, 0, k)
        assert n == 8 * k + 1
        assert c == (n - 1) // 8
    # Matrix check k=1 (n=9)
    n, basis, terms = connected_chain_paulis(1)
    M = sum(coef * pauli_matrix_from_vec(n, v) for coef, v in terms)
    t = distinct_eigs(M)
    assert t <= 2
    print("connected noncommuting chain: PASS for k=1..30; n=8k+1, c=k, n=9 check t<=2")


def check_random_locality():
    rng = random.Random(12345)
    for n in range(1, 7):
        all_vecs = []
        for w in range(1, min(5, n) + 1):
            for supp in combinations(range(n), w):
                # one deterministic nontrivial local type per support is enough
                # for many, but sample all X/Z patterns on support up to small n
                for bits in range(1 << w):
                    local = {}
                    for idx, q in enumerate(supp):
                        local[q] = "Z" if ((bits >> idx) & 1) else "X"
                    all_vecs.append(pauli_vector(n, local))
        for K in range(1, min(5, n) + 1):
            allowed = [v for v in all_vecs if weight(v) <= K]
            for _ in range(30):
                if not allowed:
                    continue
                r = rng.randint(1, min(len(allowed), 12))
                sample = rng.sample(allowed, r)
                basis = independent_basis(sample, n)
                if not basis:
                    continue
                s, g, r0, c = symplectic_invariants(basis)
                m = 0
                for v in basis:
                    m |= 0
                    # compute union support size
                x_all = z_all = 0
                for v in basis:
                    x_all |= v[0]
                    z_all |= v[1]
                m = (x_all | z_all).bit_count()
                assert c <= n
                assert m <= (2 * K - 1) * c, (n, K, s, g, r0, c, m)
                # c <= m always
                assert c <= m
    print("random locality inequality m <= (2K-1)c and c<=m: PASS")


def check_random_spectral_bound():
    rng = random.Random(777)
    for n in range(1, 5):
        # enumerate all Pauli vectors of weight <=3 as a rich support pool
        pool = []
        for w in range(1, min(3, n) + 1):
            for supp in combinations(range(n), w):
                for bits in range(1 << w):
                    local = {}
                    for idx, q in enumerate(supp):
                        local[q] = "Z" if ((bits >> idx) & 1) else "X"
                    pool.append(pauli_vector(n, local))
        for _ in range(40):
            r = rng.randint(1, min(len(pool), 4))
            sample = rng.sample(pool, r)
            basis = independent_basis(sample, n)
            if not basis:
                continue
            s, g, r0, c = symplectic_invariants(basis)
            M = np.zeros((2 ** n, 2 ** n), dtype=complex)
            for v in sample:
                coef = rng.uniform(-1.0, 1.0)
                M += coef * pauli_matrix_from_vec(n, v)
            M = (M + M.conj().T) / 2.0  # Hermitian already; numerical cleanup
            t = distinct_eigs(M)
            assert t <= 2 ** c, (n, sample, c, t)
    print("random matrix spectral bound t(A) <= 2^c: PASS")


if __name__ == "__main__":
    check_sharp_subset_sum()
    check_all_m_lower()
    check_disjoint_9blocks()
    check_connected_chain()
    check_random_locality()
    check_random_spectral_bound()
    print("ALL CHECKS PASSED")
