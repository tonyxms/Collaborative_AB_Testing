#!/usr/bin/env python3
"""Section 5 D-efficiency comparison for the main and supplementary figures."""

import argparse
import csv
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import warnings

# Set thread limits before importing numerical libraries.
for name in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[name] = "1"

import cvxpy as cp
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "methods"))
import Approximation_Algorithm as approximation
import Hierarchical_Decomposition_Algorithms as hierarchy
from Evaluation_Metrics import K_alloc_prec
from Random_Allocation import random_allocation, random_pb

N_SUBJECTS = 193
N_EXPERIMENTS = 3
COVARIATE_COLUMNS = (
    "avg_prior_percent_completion",
    "avg_prior_percent_correct",
    "Male",
    "Unknown",
)
N_BASE_COVARIATES = len(COVARIATE_COLUMNS) + 1  # Include the intercept.
REPLICATIONS = 30
PROBLEM_SETS = (246482, 246627, 246647)
SIGMAS = (1.0, 0.1)
TAUS = (0.1, 1.0, 10.0)
METHODS = ("original", "bp", "random", "random_pb", "sdp", "sdr")
METHOD_INDEX = {"random": 1, "random_pb": 2, "sdp": 3, "sdr": 4}
# Keep the original case indices to reproduce the random seeds.
# Cases 1 and 2 were excluded from this comparison.
CASES = (
    dict(
        p=5,
        notebook_index=0,
        key="no_covariates_added",
        label="No covariates added",
        sdp_time_limit=100.0,
    ),
    dict(
        p=25,
        notebook_index=3,
        key="base_plus20_random",
        label="20 covariates (rand)",
        sdp_time_limit=100.0,
    ),
    dict(
        p=55,
        notebook_index=4,
        key="base_plus50_random",
        label="50 covariates (rand)",
        sdp_time_limit=150.0,
    ),
    dict(
        p=105,
        notebook_index=5,
        key="base_plus100_random",
        label="100 covariates (rand)",
        sdp_time_limit=200.0,
    ),
)
CSV_FIELDS = (
    "case_key",
    "case",
    "sigma",
    "tau",
    "method",
    "run",
    "seed",
    "d_efficiency",
    "status",
    "solver_status",
    "warnings",
    "error",
)


def build_seed(case_index, sigma_index, tau_index, method_index, rep):
    """Retain the seed formula and case/method indices from the original analysis."""
    return (
        1_000_000
        + case_index * 100_000
        + sigma_index * 10_000
        + tau_index * 1_000
        + method_index * 100
        + rep
    )


def load_inputs():
    """Align subjects and experiments, then construct the four comparison matrices."""
    folder = ROOT / "inputs/section5_deff"
    covariates = pd.read_csv(folder / "covariates.csv")
    original = pd.read_table(folder / "original_design.txt")
    users = covariates["User_ID"].to_numpy()
    if (
        len(users) != N_SUBJECTS
        or len(set(users)) != N_SUBJECTS
        or len(original) != N_SUBJECTS * N_EXPERIMENTS
    ):
        raise ValueError("Expected 193 distinct subjects and 579 allocation rows")
    if not np.array_equal(
        original["User_ID"].to_numpy().reshape(N_SUBJECTS, N_EXPERIMENTS),
        np.repeat(users[:, None], N_EXPERIMENTS, axis=1),
    ):
        raise ValueError("Covariates and allocations must have the same subject order")
    if not np.array_equal(
        original["problem_set"].to_numpy().reshape(N_SUBJECTS, N_EXPERIMENTS),
        np.tile(PROBLEM_SETS, (N_SUBJECTS, 1)),
    ):
        raise ValueError("Unexpected experiment order in original allocations")
    original_design = original["x"].to_numpy().reshape(N_SUBJECTS, N_EXPERIMENTS)
    if set(original_design.ravel()) != {-1, 1}:
        raise ValueError("Original allocations must use -1/+1 coding")
    base_covariates = np.insert(
        covariates.loc[:, list(COVARIATE_COLUMNS)].to_numpy(), 0, 1.0, axis=1
    )
    if (
        base_covariates.shape != (N_SUBJECTS, N_BASE_COVARIATES)
        or not np.isfinite(base_covariates).all()
    ):
        raise ValueError("Expected four finite recorded covariates per subject")
    rng = np.random.default_rng(100)
    # Draw all augmentations from one stream, in the order of the original analysis.
    matrices = {N_BASE_COVARIATES: base_covariates}
    for extra in (20, 50, 100):
        added = rng.multivariate_normal(np.zeros(extra), np.identity(extra), N_SUBJECTS)
        matrices[extra + N_BASE_COVARIATES] = np.append(base_covariates, added, axis=1)
    projections = {
        p: np.identity(N_SUBJECTS) - Z @ np.linalg.inv(Z.T @ Z) @ Z.T for p, Z in matrices.items()
    }
    return matrices, projections, original_design


def sample_unit_vector(rng):
    u = rng.multivariate_normal(np.zeros(N_SUBJECTS), np.identity(N_SUBJECTS))
    length = np.linalg.norm(u, ord=2)
    while length == 0:
        u = rng.multivariate_normal(np.zeros(N_SUBJECTS), np.identity(N_SUBJECTS))
        length = np.linalg.norm(u, ord=2)
    return u / length


def iter_settings():
    """Visit cases, sigma values, and tau values in the original loop order."""
    for case in CASES:
        for sigma_index, sigma in enumerate(SIGMAS):
            for tau_index, tau in enumerate(TAUS):
                yield case, sigma_index, sigma, tau_index, tau


def generate_design(method, projection, original, sigma, tau, time_limit, rng):
    """Generate one allocation, keeping each method's directions and time limit."""
    if method == "original":
        return original
    if method == "random":
        return random_allocation(N_SUBJECTS, N_EXPERIMENTS)
    if method == "random_pb":
        return random_pb(N_SUBJECTS, N_EXPERIMENTS)
    if method == "bp":
        return hierarchy.decomp_K_experiment(
            projection, [], [sigma] * N_EXPERIMENTS, tau, allocation_meth=1
        )
    if method == "sdp":
        directions = np.array([sample_unit_vector(rng) for _ in range(N_EXPERIMENTS)])
        return hierarchy.decomp_K_experiment(
            projection,
            directions,
            [sigma] * N_EXPERIMENTS,
            tau,
            allocation_meth=0,
            t_lim=time_limit,
        )
    if method == "sdr":
        return approximation.SDPAllocation(
            projection,
            sample_unit_vector(rng),
            num_of_experiments=N_EXPERIMENTS,
            t_lim=time_limit,
        )
    raise ValueError(f"Unknown method: {method}")


def d_efficiency(projection, allocation, sigma, tau):
    """Evaluate det(precision)^(1/K) for a valid finite +/-1 design."""
    if (
        allocation.shape != (N_SUBJECTS, N_EXPERIMENTS)
        or not np.isfinite(allocation).all()
        or np.max(abs(abs(allocation) - 1)) >= 1e-5
    ):
        raise ValueError("Invalid returned design")
    determinant = np.linalg.det(K_alloc_prec(projection, allocation, [sigma] * N_EXPERIMENTS, tau))
    if not np.isfinite(determinant) or determinant <= 0:
        raise ValueError("Precision determinant is nonpositive or nonfinite")
    return float(determinant ** (1 / N_EXPERIMENTS))


def run_one(row, projection, original, time_limit, solver_status, writer, stream):
    """Write one successful or failed replication. Failures stop the experiment."""
    solver_status.clear()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            seed = row["seed"]
            np.random.seed(seed)
            random.seed(seed)
            rng = np.random.default_rng(seed)
            allocation = generate_design(
                row["method"], projection, original, row["sigma"], row["tau"], time_limit, rng
            )
            row.update(
                d_efficiency=d_efficiency(projection, allocation, row["sigma"], row["tau"]),
                status="ok",
                error="",
            )
        except Exception as error:
            row.update(d_efficiency="", status="error", error=f"{type(error).__name__}: {error}")
            raise
        finally:
            # Flush the failed row before propagating its exception to the caller.
            row.update(
                solver_status=" | ".join(solver_status),
                warnings=" | ".join(str(w.message) for w in caught),
            )
            writer.writerow(row)
            stream.flush()


def run(output, methods):
    _, projections, original = load_inputs()
    solver_status = []
    previous_solve, previous_bp = cp.Problem.solve, hierarchy.integer_program

    def solve_sdp(problem, *args, **kwargs):
        parameters = dict(kwargs.get("mosek_params", {}))
        parameters["MSK_IPAR_NUM_THREADS"] = 1
        kwargs["mosek_params"] = parameters
        value = previous_solve(problem, *args, **kwargs)
        solver_status.append("MOSEK:" + str(problem.status))
        if problem.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
            raise RuntimeError(f"SDP failed: {problem.status}")
        matrix = problem.variables()[0].value
        if matrix is None or not np.isfinite(matrix).all():
            raise RuntimeError("SDP returned no finite matrix")
        return value

    def solve_bp(matrix):
        # Separate native processes contain the Gurobi crashes seen in earlier runs.
        with tempfile.TemporaryDirectory(prefix="collab_bp_") as temporary:
            folder = Path(temporary)
            np.save(folder / "objective.npy", matrix)
            result = subprocess.run(
                [sys.executable, str(Path(__file__).with_name("bp_subproblem.py")), str(folder)],
                capture_output=True,
                text=True,
            )
            if (folder / "status.txt").exists():
                solver_status.append((folder / "status.txt").read_text())
            if result.returncode != 0:
                raise RuntimeError(
                    f"BP process exited {result.returncode}: {result.stderr.strip()}"
                )
            with np.load(folder / "solution.npz") as solution:
                return solution["Y"], solution["X"]

    output.parent.mkdir(parents=True, exist_ok=True)
    cp.Problem.solve, hierarchy.integer_program = solve_sdp, solve_bp
    count = 0
    try:
        # Exclusive creation protects saved results; choose --output for another run.
        with output.open("x", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=CSV_FIELDS)
            writer.writeheader()
            for case, sigma_index, sigma, tau_index, tau in iter_settings():
                projection = projections[case["p"]]
                # The original analysis gives every sigma=.1 SDP/SDR subproblem 200 seconds.
                time_limit = 200.0 if sigma == 0.1 else case["sdp_time_limit"]
                for method in methods:
                    n_runs = 1 if method in ("original", "bp") else REPLICATIONS
                    for rep in range(1, n_runs + 1):
                        seed = (
                            build_seed(
                                case["notebook_index"],
                                sigma_index,
                                tau_index,
                                METHOD_INDEX[method],
                                rep,
                            )
                            if method in METHOD_INDEX
                            else 0
                        )
                        row = dict(
                            case_key=case["key"],
                            case=case["label"],
                            sigma=sigma,
                            tau=tau,
                            method=method,
                            run=rep,
                            seed=seed,
                        )
                        run_one(
                            row, projection, original, time_limit, solver_status, writer, stream
                        )
                        count += 1
                print(f'Finished p={case["p"]}, sigma={sigma}, tau={tau}', flush=True)
    finally:
        cp.Problem.solve, hierarchy.integer_program = previous_solve, previous_bp
    print(f'Saved {count} rows to {output}; methods: {", ".join(methods)}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--methods", nargs="+", choices=METHODS, default=list(METHODS))
    parser.add_argument(
        "--output",
        type=Path,
        default=ROOT / "output/section5_deff/case_study_d_efficiency_all_runs.csv",
    )
    args = parser.parse_args()
    if len(set(args.methods)) != len(args.methods):
        parser.error("--methods contains duplicates")
    run(args.output.resolve(), args.methods)


if __name__ == "__main__":
    main()
