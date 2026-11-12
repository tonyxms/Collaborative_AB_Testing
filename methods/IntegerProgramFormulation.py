import numpy as np
import gurobipy as gp
from gurobipy import GRB


def integer_program(M, t_lim=50.0):
    """Maximize y.T @ M @ y with y = 2*x - 1 and binary x.

    Return (y, x) as n-by-1 arrays; t_lim is the solver limit in seconds."""
    n = len(M)

    m = gp.Model("quad")
    m.setParam("TimeLimit", t_lim)
    m.setParam("OutputFlag", 0)
    m.setParam("Threads", 1)

    x = m.addVars(n, vtype=GRB.BINARY)
    y = m.addVars(n, lb=-1, ub=1, vtype=GRB.INTEGER)
    for i in range(n):
        m.addConstr(y[i] == 2 * x[i] - 1)

    m.setObjective(
        gp.quicksum(y[i] * M[i, j] * y[j] for i in range(n) for j in range(n)), GRB.MAXIMIZE
    )

    m.optimize()

    X_list = np.array([[x[i].X] for i in range(n)])
    Y_list = np.array([[y[i].X] for i in range(n)])

    m.dispose()

    return Y_list, X_list
