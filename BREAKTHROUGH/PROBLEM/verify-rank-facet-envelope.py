#!/usr/bin/env python3
"""Numerical checks for the rank-one facet/projective-parabola construction.

The proof is in rank-facet-envelope.md. This script checks the FRT folding
factorization, its rank-one-facet PSD conversion, and every transformed slack
entry for several regular polygons. It is a check, not a substitute for proof.
"""
import math
import numpy as np


def frt_factorization(n):
    """Return vertices, facet data, and the FRT nonnegative factors S=TU."""
    theta = 2 * math.pi * np.arange(n) / n
    vertices = np.column_stack((np.cos(theta), np.sin(theta)))
    beta = math.cos(math.pi / n)
    normals = np.zeros((n, 2))
    for j in range(n):
        mid = (vertices[j] + vertices[(j + 1) % n]) / 2
        normals[j] = mid / np.linalg.norm(mid)

    axes = []
    k = n
    while k > 1:
        lo = (k + 1) // 2       # ceil(k/2), one-based
        hi = (k + 2) // 2       # ceil((k+1)/2), one-based
        mid = (vertices[lo - 1] + vertices[hi - 1]) / 2
        axis = mid / np.linalg.norm(mid)
        normal = np.array([-axis[1], axis[0]])
        # Orient the positive halfspace to contain v_1 (up to being on axis).
        if np.dot(normal, vertices[0]) < 0:
            normal = -normal
        axes.append(normal)
        k = (k + 1) // 2
    q = len(axes)
    assert q == math.ceil(math.log2(n))

    T = np.zeros((n, 2 * q))
    U = np.zeros((2 * q, n))
    for f in range(n):
        for v in range(n):
            a = normals[f].copy()
            x = vertices[v].copy()
            for i, normal in enumerate(axes):
                da = abs(np.dot(normal, a))
                dx = abs(np.dot(normal, x))
                a_out = np.dot(normal, a) < 0
                x_out = np.dot(normal, x) < 0
                if a_out:
                    T[f, 2 * i] = math.sqrt(2) * da
                else:
                    T[f, 2 * i + 1] = math.sqrt(2) * da
                if x_out:
                    U[2 * i + 1, v] = math.sqrt(2) * dx
                else:
                    U[2 * i, v] = math.sqrt(2) * dx
                if a_out:
                    a = a - 2 * np.dot(normal, a) * normal
                if x_out:
                    x = x - 2 * np.dot(normal, x) * normal
            assert abs(beta - np.dot(a, x)) < 2e-8
    S = beta - normals @ vertices.T
    return vertices, normals, beta, S, T, U


def check_psd_and_projective(n):
    vertices, normals, beta, S, T, U = frt_factorization(n)
    assert np.min(T) >= 0 and np.min(U) >= 0
    fold_error = np.max(np.abs(S - T @ U))
    q = T.shape[1]

    # Rank-one facet factors X_f and unrestricted diagonal vertex factors Y_v.
    roots = np.sqrt(T)
    X = np.array([np.outer(row, row) for row in roots])
    Y = np.array([np.diag(U[:, v]) for v in range(n)])
    psd_values = np.einsum("fij,vji->fv", X, Y)
    psd_error = np.max(np.abs(S - psd_values))
    assert np.max(np.linalg.matrix_rank(X, tol=1e-8)) <= 1

    # Rotate so that (-1,0) is not a vertex, then map the circle to a parabola.
    phi = math.pi / (2 * n)
    R = np.array([[math.cos(phi), -math.sin(phi)],
                  [math.sin(phi), math.cos(phi)]])
    source = vertices @ R.T
    assert np.min(1 + source[:, 0]) > 1e-10
    delta = 1 + source[:, 0]
    target = np.column_stack((source[:, 1] / delta,
                              (1 - source[:, 0]) / delta))
    parabola_error = np.max(np.abs(target[:, 1] - target[:, 0] ** 2))
    assert len(np.unique(np.round(target[:, 0], 12))) == n

    # Compute target facet slacks directly from consecutive transformed vertices.
    interior = np.array([0.0, 1.0])  # F(0,0)
    target_S = np.zeros((n, n))
    kappas = np.zeros(n)
    for f in range(n):
        p, r = target[f], target[(f + 1) % n]
        tangent = r - p
        normal = np.array([-tangent[1], tangent[0]])
        values = normal @ (target - p).T
        interior_value = np.dot(normal, interior - p)
        if interior_value < 0:
            values = -values
            interior_value = -interior_value
        assert interior_value > 0
        target_S[f] = values
        ratio = np.zeros(n)
        mask = np.abs(S[f]) > 1e-9
        ratio[mask] = delta[mask] * target_S[f, mask] / S[f, mask]
        # Incident entries are 0/0. Every other ratio must be one constant.
        kappas[f] = np.median(ratio[mask])
        assert kappas[f] > 0
        assert np.max(np.abs(ratio[mask] - kappas[f])) < 2e-7

    transformed = np.einsum("fij,vji->fv", kappas[:, None, None] * X,
                            Y / delta[:, None, None])
    projective_error = np.max(np.abs(target_S - transformed))
    print(f"n={n:2d}, q={q:2d}, t/s={n/q:.6f}, "
          f"fold={fold_error:.2e}, psd={psd_error:.2e}, "
          f"parabola={parabola_error:.2e}, projective={projective_error:.2e}")
    assert max(fold_error, psd_error, parabola_error, projective_error) < 5e-7


if __name__ == "__main__":
    for n in (3, 4, 5, 8, 16, 32):
        check_psd_and_projective(n)
    print("All folding, rank, and projective-slack checks passed.")
