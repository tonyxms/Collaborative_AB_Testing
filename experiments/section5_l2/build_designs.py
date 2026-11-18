#!/usr/bin/env python3
"""Optional reconstruction of the GREED-BP and GREED-SDP designs for Figures 5/6."""
import argparse
import csv
import os
from pathlib import Path
import shutil
import sys

for name in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[name] = "1"

import numpy as np
import pandas as pd

PROJECT = Path(__file__).resolve().parents[2]
N_SUBJECTS = 193
N_EXPERIMENTS = 3
METHODS = {
    "GREED-BP": "",
    "GREED-SDP": "_sdp",
    "SDR": "_sdr",
    "RAND": "_random",
    "PB": "_random_pb",
}
SETTINGS = {"experiment": 0, "rand20": 20, "rand50": 50, "rand100": 100}
SEEDS = {"experiment": 100, "rand20": 320, "rand50": 350, "rand100": 400}
SDP_LIMITS = {"experiment": 100, "rand20": 100, "rand50": 100, "rand100": 120}


def prepare_case(case, input_dir):
    tag = "" if case == "experiment" else "_" + case
    paths = {
        method: input_dir / ("design_bias_mse_experiment" + tag + suffix + ".txt")
        for method, suffix in METHODS.items()
    }
    designs = {
        method: pd.read_csv(path, sep="\t", float_precision="round_trip")
        for method, path in paths.items()
    }
    reference = designs["GREED-BP"].drop(columns="x")
    covariates = [
        column for column in reference.columns if column not in ("User_ID", "problem_set")
    ]
    users = reference["User_ID"].drop_duplicates().tolist()
    experiments = sorted(reference["problem_set"].unique().tolist())
    assert len(covariates) == 4 + SETTINGS[case] and len(users) == N_SUBJECTS
    assert len(experiments) == N_EXPERIMENTS and len(reference) == len(users) * len(experiments)
    assert not reference.duplicated(["User_ID", "problem_set"]).any()
    for design in designs.values():
        assert design.drop(columns="x").equals(
            reference
        ), "Covariates or row order differ across methods"
        assert set(design["x"]) == {-1, 1}
    # Each subject contributes one covariate vector to the design optimization.
    assert (reference.groupby("User_ID")[covariates].nunique() == 1).all().all()
    Z = np.insert(
        reference.drop_duplicates("User_ID")[covariates].to_numpy(dtype=float), 0, 1.0, axis=1
    )
    assert np.isfinite(Z).all() and np.linalg.matrix_rank(Z) == Z.shape[1]
    P = np.eye(N_SUBJECTS) - Z @ np.linalg.inv(Z.T @ Z) @ Z.T
    rng = np.random.default_rng(SEEDS[case])
    U = np.array(
        [
            rng.multivariate_normal(np.zeros(N_SUBJECTS), np.eye(N_SUBJECTS))
            for _ in range(N_EXPERIMENTS)
        ]
    )
    U /= np.linalg.norm(U, ord=2, axis=1, keepdims=True)
    return paths, users, experiments, Z, P, U


def build_case(case, prepared, out, tau):
    import cvxpy as cp
    import gurobipy as gp
    import Approximation_Algorithm as aa
    import Hierarchical_Decomposition_Algorithms as hd

    paths, users, experiments, Z, P, U = prepared
    method = ""
    step = 0

    def record(status, objective=None, bound=None, gap=None):
        path = out / "solver_status.csv"
        first = not path.exists()
        with path.open("a", newline="") as stream:
            writer = csv.writer(stream)
            if first:
                writer.writerow(
                    ["setting", "method", "step", "status", "objective", "bound", "gap"]
                )
            writer.writerow([case, method, step, status, objective, bound, gap])

    def bp(M, t_lim=50.0):
        nonlocal step
        step += 1
        with gp.Env(empty=True) as env:
            env.setParam("OutputFlag", 0)
            env.start()
            with gp.Model("quad", env=env) as model:
                model.setParam("TimeLimit", t_lim)
                model.setParam("OutputFlag", 0)
                model.setParam("Threads", 1)
                model.setParam("NodefileStart", 0.5)
                model.setParam("NodefileDir", str(out))
                model.setParam("Seed", 0)
                n = len(M)
                x = model.addVars(n, vtype=gp.GRB.BINARY)
                y = model.addVars(n, lb=-1, ub=1, vtype=gp.GRB.INTEGER)
                for i in range(n):
                    model.addConstr(y[i] == 2 * x[i] - 1)
                model.setObjective(
                    gp.quicksum(y[i] * float(M[i, j]) * y[j] for i in range(n) for j in range(n)),
                    gp.GRB.MAXIMIZE,
                )
                model.optimize()
                status = {2: "optimal", 9: "time_limit"}.get(model.Status, str(model.Status))
                record(
                    status,
                    model.ObjVal if model.SolCount else None,
                    model.ObjBound if model.SolCount else None,
                    model.MIPGap if model.SolCount else None,
                )
                if not model.SolCount:
                    raise RuntimeError(f"No feasible BP solution: {case}, step {step}")
                X = np.array([[x[i].X] for i in range(n)])
                Y = np.array([[y[i].X] for i in range(n)])
                assert np.max(np.abs(Y - np.round(Y))) < 1e-6
                return np.round(Y), np.round(X)

    def sdp(M, t_lim=50.0):
        nonlocal step
        step += 1
        n = len(M)
        Y = cp.Variable((n, n), symmetric=True)
        prob = cp.Problem(cp.Maximize(cp.trace(M @ Y)), [Y >> 0] + [Y[k, k] == 1 for k in range(n)])
        prob.solve(
            solver=cp.MOSEK,
            mosek_params={"MSK_DPAR_OPTIMIZER_MAX_TIME": t_lim, "MSK_IPAR_NUM_THREADS": 1},
            verbose=False,
        )
        record(prob.status, prob.value)
        if Y.value is None or prob.status not in ("optimal", "optimal_inaccurate"):
            raise RuntimeError(f"SDP failed: {case}, step {step}, {prob.status}")
        return Y.value

    hd.integer_program = bp
    aa.P1_SDP = sdp
    for method, allocation in [("GREED-BP", 1), ("GREED-SDP", 0)]:
        step = 0
        X = hd.decomp_K_experiment(
            P, U, [1.0] * N_EXPERIMENTS, tau, allocation_meth=allocation, t_lim=SDP_LIMITS[case]
        )
        assert X.shape == (N_SUBJECTS, N_EXPERIMENTS) and set(X.ravel()) == {-1, 1}
        with paths[method].open(newline="") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            fields = reader.fieldnames
            rows = list(reader)
        lookup = {
            (str(uid), str(e)): int(X[i, j])
            for i, uid in enumerate(users)
            for j, e in enumerate(experiments)
        }
        for row in rows:
            row["x"] = str(lookup[(row["User_ID"], row["problem_set"])]) + ".0"
        with (out / paths[method].name).open("x", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    for method in ("SDR", "RAND", "PB"):
        shutil.copy2(paths[method], out / paths[method].name)
    print(case, "designs saved", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=PROJECT / "inputs/section5_l2")
    parser.add_argument("--output-dir", type=Path, default=PROJECT / "output/section5_l2_designs")
    parser.add_argument(
        "--design-tau",
        type=float,
        default=1.673312163244663,
        help="Empirical SD of fitted effects; default matches parameters.rds",
    )
    parser.add_argument("--cases", nargs="+", choices=list(SETTINGS), default=list(SETTINGS))
    args = parser.parse_args()
    if args.design_tau <= 0 or not args.design_tau < float("inf"):
        parser.error("--design-tau must be positive and finite")
    prepared = {case: prepare_case(case, args.input_dir) for case in args.cases}
    args.output_dir.mkdir(parents=True, exist_ok=False)
    sys.path.insert(0, str(PROJECT / "methods"))
    for case, values in prepared.items():
        build_case(case, values, args.output_dir, args.design_tau)


if __name__ == "__main__":
    main()
