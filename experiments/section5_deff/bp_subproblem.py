#!/usr/bin/env python3
"""Solve one BP subproblem in a separate process, without rounding its values.

Usage: python bp_subproblem.py DIRECTORY
Read DIRECTORY/objective.npy, write status.txt and solution.npz (arrays Y and X).
A failed solve exits with an error and is not retried.
"""

import faulthandler
from pathlib import Path
import sys

faulthandler.enable()

import numpy as np
import gurobipy as gp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "methods"))
from IntegerProgramFormulation import integer_program

BP_TIME_LIMIT = 50.0


def main():
    folder = Path(sys.argv[1])
    matrix = np.load(folder / "objective.npy")

    class RecordedModel(gp.Model):
        def optimize(self):
            super().optimize()
            status = {gp.GRB.OPTIMAL: "optimal", gp.GRB.TIME_LIMIT: "time_limit"}.get(
                self.Status, str(self.Status)
            )
            (folder / "status.txt").write_text("Gurobi:" + status)
            if not self.SolCount:
                raise RuntimeError("BP returned no feasible incumbent")

    # Capture the status before integer_program releases its model.
    gp.Model = RecordedModel
    Y, X = integer_program(matrix, t_lim=BP_TIME_LIMIT)
    if (
        not np.isfinite(Y).all()
        or np.max(abs(abs(Y) - 1)) >= 1e-5
        or np.max(abs(Y - (2 * X - 1))) >= 1e-5
    ):
        raise ValueError("Invalid BP integer coding")
    np.savez(folder / "solution.npz", Y=Y, X=X)


if __name__ == "__main__":
    main()
