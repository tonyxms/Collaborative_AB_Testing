import cvxpy as cp
import numpy as np
import random


def P1_SDP(M, t_lim=50.0):
    """Solve max trace(M @ Y), subject to diag(Y) = 1 and Y positive semidefinite."""
    n = len(M)

    Y = cp.Variable((n, n), symmetric=True)

    constraints = [Y >> 0]

    constraints += [Y[k, k] == 1 for k in range(n)]

    prob = cp.Problem(cp.Maximize(cp.trace(M @ Y)), constraints)

    prob.solve(solver=cp.MOSEK, mosek_params={"MSK_DPAR_OPTIMIZER_MAX_TIME": t_lim}, verbose=False)

    return Y.value


def SDPAllocation(
    M, u, num_of_experiments=1, diag_offset=10 ** (-8), assignment_method=0, t_lim=50.0
):
    """Return n-by-K SDR allocations using unit direction u.

    assignment_method=0 uses signs; 1 uses the original ordered allocation.
    diag_offset and eigenvalue clipping stabilize the SDP factorization.
    Multiple experiments use complete QR and Python random column sampling."""
    n = len(M)

    Y = P1_SDP(M, t_lim=t_lim)

    eigval, eigvec = np.linalg.eigh(Y + np.diag([diag_offset] * n))
    for i in range(n):
        if eigval[i] <= 0:
            eigval[i] = 0
    V = (eigvec @ np.sqrt(np.diag(eigval))).T

    if num_of_experiments > 1:
        U = np.linalg.qr(np.array([u]).T, mode="complete")[0]
        U = U[:, random.sample(range(n), num_of_experiments)]

    X = np.zeros((n, num_of_experiments))

    if assignment_method == 0:
        if num_of_experiments == 1:
            for k in range(n):
                u_dot_vk = np.dot(u, V[:, k])
                if u_dot_vk >= 0:
                    X[k, 0] = 1
                else:
                    X[k, 0] = -1
        else:
            for j in range(num_of_experiments):
                for k in range(n):
                    uj_dot_vk = np.dot(U[:, j], V[:, k])
                    if uj_dot_vk >= 0:
                        X[k, j] = 1
                    else:
                        X[k, j] = -1

    if assignment_method == 1:
        if num_of_experiments == 1:
            dot_product_list = np.zeros(n)
            for k in range(n):
                dot_product_list[k] = np.dot(u, V[:, k])
            argsorted_dot_product_list = np.argsort(dot_product_list)
            median_index = (n - 1) / 2
            for k in range(n):
                if argsorted_dot_product_list[k] <= median_index:
                    X[k, 0] = -1
                else:
                    X[k, 0] = 1
        else:
            for j in range(num_of_experiments):
                dot_product_list = np.zeros(n)
                for k in range(n):
                    dot_product_list[k] = np.dot(U[:, j], V[:, k])
                argsorted_dot_product_list = np.argsort(dot_product_list)
                median_index = (n - 1) / 2
                for k in range(n):
                    if argsorted_dot_product_list[k] <= median_index:
                        X[k, j] = -1
                    else:
                        X[k, j] = 1

    return X
