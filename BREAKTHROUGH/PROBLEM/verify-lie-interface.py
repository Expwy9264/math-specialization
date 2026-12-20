from itertools import product
import numpy as np

X = np.array([[0.0, 1.0], [1.0, 0.0]])
Z = np.array([[1.0, 0.0], [0.0, -1.0]])
g = 1 / np.sqrt(2)
assert np.allclose(np.linalg.eigvalsh(g * (X + Z)), [-1.0, 1.0])
for n in range(2, 11):
    vals = {sum(signs) for signs in product((-1, 1), repeat=n)}
    assert vals == set(range(-n, n + 1, 2)), (n, sorted(vals))
    prod_alg = {tuple(M.flatten().tolist()) for M in (np.eye(2), X, Z, X @ Z)}
    assert len(prod_alg) == 4  # a full M_2 basis already appears locally
    print(f'n={n}: spectrum={sorted(vals)}; distinct={len(vals)}; local algebra dimension=4')
print('all interface-normalization checks passed')
