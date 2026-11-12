import numpy as np


def two_alloc_prec(M, X_1, X_2, sigma_1, sigma_2, tau):
    """Return the 2-by-2 treatment-effect precision matrix.

    M is n-by-n; X_1 and X_2 are allocation columns; sigma_1, sigma_2
    and tau are error and subject-effect standard deviations."""
    Prec = np.zeros((2, 2))

    c = (sigma_1**2 + tau**2) * (sigma_2**2 + tau**2) - tau**4

    Prec[0, 0] = (1 / c) * (sigma_2**2 + tau**2) * (X_1.T @ M @ X_1).item()

    Prec[0, 1] = Prec[1, 0] = (1 / c) * (-(tau**2)) * (X_1.T @ M @ X_2).item()

    Prec[1, 1] = (1 / c) * (sigma_1**2 + tau**2) * (X_2.T @ M @ X_2).item()

    return Prec


def K_alloc_prec(M, X, Sigma, tau):
    """Return the K-by-K treatment-effect precision matrix (Proposition 1).

    M is n-by-n, X is n-by-K, Sigma contains K error standard deviations,
    and tau is the subject-effect standard deviation."""
    K = len(Sigma)

    Prec = np.zeros((K, K))

    c = 1 + (tau**2) * sum([sigma_l ** (-2) for sigma_l in Sigma])

    Q = [sigma_j ** (-2) * (c - tau**2 * sigma_j ** (-2)) for sigma_j in Sigma]

    R = [
        [-(tau**2) * Sigma[j] ** (-2) * Sigma[l] ** (-2) if j > l else 0 for j in range(K)]
        for l in range(K - 1)
    ]

    for i in range(K):
        for j in range(i, K):
            if i == j:
                Prec[i, j] = (1 / c) * Q[i] * (X[:, i].T @ M @ X[:, i]).item()
            else:
                Prec[i, j] = (1 / c) * R[i][j] * (X[:, i].T @ M @ X[:, j]).item()
                Prec[j, i] = (1 / c) * R[i][j] * (X[:, i].T @ M @ X[:, j]).item()

    return Prec
