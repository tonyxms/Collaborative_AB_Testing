"""Solve one Section 4 BP subproblem in a separate process.

Called by run_simulation.py as: bp_subproblem.py INPUT.npy OUTPUT.npz.
The output contains the raw Y/X arrays and a short solver-status string.
"""

import faulthandler
import sys
from pathlib import Path

import numpy as np
import gurobipy as gp

# Select the Section 4 formulation before importing the method.
sys.path.insert(0, str(Path(__file__).resolve().parent / "frozen_methods"))
from IntegerProgramFormulation import integer_program


def main():
    faulthandler.enable()
    matrix = np.load(sys.argv[1])
    env = gp.Env(empty=True)
    env.setParam("OutputFlag", 0)
    env.start()
    original_model_factory = gp.Model
    created_models = []

    def make_model(*args, **kwargs):
        # Preserve the method API while setting one thread and exposing solve status.
        model = original_model_factory(*args, env=env, **kwargs)
        model.Params.Threads = 1
        created_models.append(model)
        return model

    gp.Model = make_model
    y, x = integer_program(matrix)
    model = created_models[0]
    # integer_program already raises when no solution exists, while reading x[i].X.
    # Preserve the status values used by the existing result writer (9 = time limit).
    status = "optimal" if model.Status == gp.GRB.OPTIMAL else f"feasible_status_{model.Status}"
    np.savez(sys.argv[2], Y=y, X=x, status=status)
    model.dispose()
    env.dispose()


if __name__ == "__main__":
    main()
