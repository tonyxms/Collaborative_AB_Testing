import numpy as np
from Approximation_Algorithm import SDPAllocation
from IntegerProgramFormulation import integer_program


def decomp_two_experiment(P_Z_comp, u_1, u_2, sigma_1, sigma_2, tau, allocation_meth=0, t_lim=50.0):
    """Construct two allocations by sequential SDP (0) or BP (1) subproblems.

    P_Z_comp is n-by-n; u_1 and u_2 are unit directions.
    sigma_1, sigma_2 and tau are error and subject-effect standard deviations."""
    if allocation_meth == 0:
        X_1 = SDPAllocation(P_Z_comp, u_1, t_lim=t_lim)
    if allocation_meth == 1:
        X_1 = integer_program(P_Z_comp)[0]

    C_2 = (1 / ((sigma_1**2 + tau**2) * (sigma_2**2 + tau**2) - tau**4)) * (
        (sigma_1**2 + tau**2) * P_Z_comp
        - (tau**4 / ((sigma_2**2 + tau**2) * (X_1.T @ P_Z_comp @ X_1)))
        * ((P_Z_comp @ X_1) @ (P_Z_comp @ X_1).T)
    )

    if allocation_meth == 0:
        X_2 = SDPAllocation(C_2, u_2, t_lim=t_lim)
    if allocation_meth == 1:
        X_2 = integer_program(C_2)[0]

    return X_1, X_2


def greedy_submatrix(P_Z_comp, X_sub, Sigma, tau):
    """Return the precision submatrix for the n-by-J allocations X_sub.

    Sigma contains all K error standard deviations; tau is the subject SD."""
    J = len(X_sub[0, :])

    Prec_sub = np.zeros((J, J))

    c = 1 + (tau**2) * sum([sigma_l ** (-2) for sigma_l in Sigma])

    Q_sub = [Sigma[j] ** (-2) * (c - tau**2 * Sigma[j] ** (-2)) for j in range(J)]

    R_sub = [
        [-(tau**2) * Sigma[j] ** (-2) * Sigma[l] ** (-2) if j > l else 0 for j in range(J)]
        for l in range(J - 1)
    ]

    for i in range(J):
        for j in range(i, J):
            if i == j:
                Prec_sub[i, j] = (1 / c) * Q_sub[i] * X_sub[:, i].T @ P_Z_comp @ X_sub[:, i]
            else:
                Prec_sub[i, j] = (1 / c) * R_sub[i][j] * X_sub[:, i].T @ P_Z_comp @ X_sub[:, j]
                Prec_sub[j, i] = (1 / c) * R_sub[i][j] * X_sub[:, i].T @ P_Z_comp @ X_sub[:, j]

    return Prec_sub


def decomp_K_experiment(P_Z_comp, U, Sigma, tau, allocation_meth=0, t_lim=50.0):
    """Return n-by-K GREED-SDP (0) or GREED-BP (1) allocations.

    P_Z_comp = I - Z @ inv(Z.T @ Z) @ Z.T; U has K unit directions.
    Sigma contains K error standard deviations; tau is the subject SD.
    Greedy updates follow the paper's precision-matrix decomposition."""
    n = len(P_Z_comp)

    K = len(Sigma)

    c = 1 + (tau**2) * sum([sigma_l ** (-2) for sigma_l in Sigma])

    Q = [sigma_j ** (-2) * (c - tau**2 * sigma_j ** (-2)) for sigma_j in Sigma]

    R = [
        [-(tau**2) * Sigma[j] ** (-2) * Sigma[l] ** (-2) if j > l else 0 for j in range(K)]
        for l in range(K - 1)
    ]

    X = np.zeros((n, K))

    if allocation_meth == 0:
        X_0 = SDPAllocation(P_Z_comp, U[0], t_lim=t_lim)
    if allocation_meth == 1:
        X_0 = integer_program(P_Z_comp)[0]

    for i in range(n):
        X[i, 0] = X_0[i, 0]

    B_jm1 = (1 / c) * R[0][1] * P_Z_comp @ np.reshape(X[:, 0], (n, 1))
    for j in range(1, K):
        C_j = (1 / c) * Q[j] * P_Z_comp - B_jm1 @ np.linalg.inv(
            greedy_submatrix(P_Z_comp, X[:, [i for i in range(j)]], Sigma, tau)
        ) @ B_jm1.T

        if allocation_meth == 0:
            X_j = SDPAllocation(C_j, U[j], t_lim=t_lim)
        if allocation_meth == 1:
            X_j = integer_program(C_j)[0]

        for i in range(n):
            X[i, j] = X_j[i, 0]

        if j != K - 1:
            B_jm1 = (1 / c) * R[0][j + 1] * P_Z_comp @ np.reshape(X[:, 0], (n, 1))
            for i in range(1, j + 1):
                B_jm1 = np.append(
                    B_jm1, (1 / c) * R[i][j + 1] * P_Z_comp @ np.reshape(X[:, i], (n, 1)), axis=1
                )

    return X
