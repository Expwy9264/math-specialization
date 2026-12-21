#!/usr/bin/env python3
"""Independent checks for final-theorem.md and technical-lemmas.md.

The analytic proof does not depend on this script.  The matrix tests are
finite sanity checks, not numerical substitutes for the proof.
"""
from itertools import combinations
from math import comb, e, log, log2
from fractions import Fraction

import numpy as np


def check_explicit_constants():
    rho = 2.0 ** -32
    R = 1000
    p = 1 + 1 / R
    q = R + 1
    a = 2 ** 196
    assert a == int(np.ceil(16 * rho ** -6))

    # delta = 1 / (8 * (800*a)^4) = 800^-4 * 2^-787.
    log2_delta = -787 - 4 * log2(800)
    log_delta = log(2) * log2_delta
    B0 = 1 - log_delta
    log2_u = 12 * log2_delta
    bp = 1 + p * (p - 1) / (4 * rho)
    log2_v = -(q / p) * log2(bp)

    assert -827 < log2_delta < -823
    assert 1 < B0 < 2 ** 10
    assert log2_u > -9924
    assert log2_v < -20000

    # ev < u (using e < 2^2).
    assert log2_v + 2 < log2_u

    # 2e*delta^11 <= exp(-8*B0), compared in the logarithm.
    assert log(2) + 1 + 11 * log_delta < -8 * B0

    # beta/u = log(u/(ev))/q > 6.  Use only the displayed coarse bounds.
    log_ratio_lb = 10074 * log(2)
    assert log_ratio_lb / q > 6
    assert log2(6) - 9924 > -9969

    # 16*delta*B0*lambda < 2^-9969 < beta, lambda=2^-9160.
    assert 4 - 823 + 10 - 9160 == -9969

    # delta*lambda*n0 > 2^13, hence h >= delta*lambda*n0/2 >= 4096.
    assert -827 - 9160 + 10000 == 13
    assert log(5) - 6144 < -97 * log(2)

    # The base-2 exponent before replacing it by c=2^-10000 exceeds 2^-9989.
    assert 1 / (4 * log(2)) > 2 ** -2
    assert -827 - 9160 - 2 == -9989

    # Legality of the Schatten parameter choice.
    assert (bp - 1) * rho <= p * (p - 1) * (1 - rho) ** p + 1e-12
    print("PASS constants: c=2^-10000 and n0=2^10000 are consistent")


def check_hypergeometric_union_bound():
    # For a fixed alpha of size k, exhaustively sample all l-subsets S.
    # This checks Pr(|alpha cap S|>h) <= C(l,h)*(k/n)^h in small cases.
    for n in range(1, 10):
        universe = tuple(range(n))
        for l in range(1, n + 1):
            samples = list(combinations(universe, l))
            for k in range(n + 1):
                alpha = set(range(k))
                for h in range(l + 1):
                    bad = sum(len(alpha.intersection(S)) > h for S in samples)
                    ratio = Fraction(k, n) ** h
                    rhs = comb(l, h) * ratio
                    assert Fraction(bad, len(samples)) <= rhs
    print("PASS sampling: exhaustive hypergeometric union bound for n<=9")


def eig_power(X, power):
    vals, vecs = np.linalg.eigh((X + X.T) / 2)
    vals = np.clip(vals, 0, None)
    return (vecs * vals ** power) @ vecs.T


def psd_sqrt(X):
    return eig_power(X, 0.5)


def trace_power(X, power):
    vals = np.linalg.eigvalsh((X + X.T) / 2)
    return float(np.sum(np.clip(vals, 0, None) ** power))


def subset_order(n):
    order = [()]
    for j in range(n):
        order += [alpha + (j,) for alpha in list(order)]
    return order


def weighted_decomposition(Qs, rho, b):
    """Implement the induction in W.2, including all degenerate blocks."""
    n = int(round(log2(len(Qs))))
    assert len(Qs) == 2 ** n
    s = Qs[0].shape[0]
    tails = [np.array(Q, dtype=float) for Q in Qs]
    for j in range(n):
        old_alphas = subset_order(j)
        W = np.zeros((len(old_alphas) * s,) * 2)
        for i, alpha in enumerate(old_alphas):
            W[i*s:(i+1)*s, i*s:(i+1)*s] = b ** len(alpha) * np.eye(s)
        Wsqrt = psd_sqrt(W)
        Winvsqrt = eig_power(W, -0.5)  # W is strictly positive here.
        newtails = []
        for t in range(len(tails) // 2):
            Gminus, Gplus = tails[2*t], tails[2*t+1]
            Xminus = Wsqrt @ Gminus @ Wsqrt
            Xplus = Wsqrt @ Gplus @ Wsqrt
            A = (Xplus + Xminus) / 2
            B = (Xplus - Xminus) / 2
            U = (psd_sqrt(A + rho*B) + psd_sqrt(A - rho*B)) / 2
            V = (psd_sqrt(A + rho*B) - psd_sqrt(A - rho*B)) / 2
            J = np.zeros((2*W.shape[0],) * 2)
            J[:W.shape[0], :W.shape[0]] = Winvsqrt
            J[W.shape[0]:, W.shape[0]:] = Winvsqrt
            UV = np.vstack((U, V))
            newtails.append(J @ UV @ UV.T @ J)
        tails = newtails
    return tails[0]


def character(alpha, bits):
    ans = 1
    for i in alpha:
        ans *= bits[i]
    return ans


def check_weighted_lemma():
    rng = np.random.default_rng(20261221)
    p = 1.5
    q = p / (p - 1)
    rho = 0.5
    bp = 1 + p * (p - 1) / (4 * rho)
    b = bp ** (1 / p)
    v = b ** (-q)

    # Direct two-point inequality, with zero and rank-definite inputs included.
    for dim in range(1, 5):
        for trial in range(12):
            if trial == 0:
                X0 = np.zeros((dim, dim))
                X1 = np.zeros((dim, dim))
            else:
                r0 = trial % (dim + 1)
                r1 = (trial + 1) % (dim + 1)
                B0 = rng.normal(size=(dim, r0))
                B1 = rng.normal(size=(dim, r1))
                X0, X1 = B0 @ B0.T, B1 @ B1.T
            A, B = (X0 + X1) / 2, (X0 - X1) / 2
            U = (psd_sqrt(A + rho*B) + psd_sqrt(A - rho*B)) / 2
            V = (psd_sqrt(A + rho*B) - psd_sqrt(A - rho*B)) / 2
            lhs = trace_power(U @ U + b * V @ V, p)
            rhs = (trace_power(X0, p) + trace_power(X1, p)) / 2
            assert lhs <= rhs + 2e-8 * (1 + abs(rhs))

    # Full coordinate-by-coordinate decomposition, including the Schatten bound.
    for n in (1, 2, 3):
        for s in (1, 2):
            Qs = []
            for _ in range(2 ** n):
                C = rng.normal(size=(s, s))
                Qs.append(C @ C.T + 0.03 * np.eye(s))
            scale = s / max(np.trace(Q) for Q in Qs)
            Qs = [scale * Q for Q in Qs]
            G = weighted_decomposition(Qs, rho, b)
            alphas = subset_order(n)
            E = []
            bits_list = []
            for x in range(2 ** n):
                # The recursion treats each adjacent pair as (z=-1,z=+1).
                bits = [-1 if (x >> i) & 1 == 0 else 1 for i in range(n)]
                bits_list.append(bits)
                blocks = [character(alpha, bits) * np.eye(s) for alpha in alphas]
                E.append(np.concatenate(blocks, axis=1))

            for x, bits in enumerate(bits_list):
                noise = np.zeros((s, s))
                for y, other in enumerate(bits_list):
                    weight = np.prod([1 + rho*bits[i]*other[i] for i in range(n)])
                    noise += weight * Qs[y]
                noise /= 2 ** n
                reconstructed = E[x] @ G @ E[x].T
                assert np.linalg.norm(reconstructed - noise) < 2e-7

            Wdiag = np.concatenate([b ** len(alpha) * np.ones(s) for alpha in alphas])
            M = np.sqrt(Wdiag)[:, None] * G * np.sqrt(Wdiag)[None, :]
            schatten = trace_power(M, p)
            average = sum(trace_power(Q, p) for Q in Qs) / len(Qs)
            assert schatten <= average + 2e-7 * (1 + average)

            # A real Gram square root gives F_alpha; check both energy formulas.
            F = psd_sqrt(G)
            energies = []
            for i, alpha in enumerate(alphas):
                Fa = F[i*s:(i+1)*s, :]
                energies.append(float(np.sum(Fa * Fa)))
            assert sum(energies) <= s + 2e-7
            u = (1 + v) / 2
            assert v < u < 1
            tail = sum(en for alpha, en in zip(alphas, energies) if len(alpha) > u*n)
            tail_bound = s ** (1 + 1/q) * (e*v/u) ** (u*n/q)
            assert tail <= tail_bound + 2e-7
    print("PASS weighted lemma: two-point, full decomposition, Schatten and tail checks")


def check_full_affine_dimension_examples():
    # Exact integer row elimination modulo a prime, on [1,z(x)].
    prime = 1000003
    for n in range(3, 7):
        triples = list(combinations(range(n), 3))
        rows = []
        for x in range(2 ** n):
            bits = [1 if (x >> i) & 1 == 0 else -1 for i in range(n)]
            rows.append([1] + [character(T, bits) % prime for T in triples])
        rank = 0
        for col in range(len(triples) + 1):
            pivot = next((r for r in range(rank, len(rows)) if rows[r][col] % prime), None)
            if pivot is None:
                continue
            rows[rank], rows[pivot] = rows[pivot], rows[rank]
            inv = pow(rows[rank][col], -1, prime)
            rows[rank] = [(v * inv) % prime for v in rows[rank]]
            for r in range(len(rows)):
                if r != rank and rows[r][col] % prime:
                    factor = rows[r][col]
                    rows[r] = [(a - factor*b) % prime for a, b in zip(rows[r], rows[rank])]
            rank += 1
        assert rank == len(triples) + 1
    print("PASS affine dimension: full rank for the explicit examples n=3,...,6")


if __name__ == "__main__":
    check_explicit_constants()
    check_hypergeometric_union_bound()
    check_full_affine_dimension_examples()
    check_weighted_lemma()
    print("ALL CHECKS PASSED")
