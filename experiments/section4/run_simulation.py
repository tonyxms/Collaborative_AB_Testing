"""Recompute Section 4 Figures 2 and 3 with the original random-input sequence."""

import argparse
import csv
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile

# Set numerical-library threads and the Section 4 import path before loading methods.
for name in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[name] = "1"

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE / "frozen_methods"))

import cvxpy as cp
import numpy as np
import Approximation_Algorithm as approximation
import Hierarchical_Decomposition_Algorithms as hierarchy
from Evaluation_Metrics import K_alloc_prec
from Random_Allocation import random_allocation, random_pb

N = 96
REPLICATIONS = 100
COVARIATE_COUNTS = (10, 70)
EXPERIMENT_COUNTS = (4, 8)
SUBJECT_SCALES = (0.25, 2)
SIGN_TOLERANCE = 1e-5
METHODS = ("RAND", "PB", "SDR", "GREED-SDP", "GREED-BP")
# Randomized designs use replicate 1..100 and the single BP design uses replicate 0.
OUTPUT_COLUMNS = (
    "case_id",
    "p",
    "K",
    "tau",
    "method",
    "replicate",
    "d_efficiency",
    "var_first",
    "var_last",
    "solver_status",
)


def case_name(p, k, tau):
    """Use the setting labels in the saved Section 4 result table."""
    return f"p{p}_k{k}_tau{'0p25' if tau == 0.25 else '2'}"


CASES = [
    case_name(p, k, tau)
    for p in COVARIATE_COUNTS
    for k in EXPERIMENT_COUNTS
    for tau in SUBJECT_SCALES
]


def generate_inputs():
    """Generate the original 100 draws for each displayed setting.

    The original analysis generated five covariate matrices for p=10 and the figures use only the first. 
    The other four are consumed to ensure that p=70 starts at the original random state. 
    Their projections and optimized designs are not needed. 
    Always generate all 100 draws before selecting a small run.

    Each draw retains the tuple order: RAND, PB, SDR direction, greedy directions, and Python random state before SDR's QR-column selection.
    """
    rng = np.random.default_rng(100)
    np.random.seed(100)
    random.seed(100)
    cases = {}
    for p in COVARIATE_COUNTS:
        n_covariate_draws = 5 if p == 10 else 1
        for covariate_draw in range(n_covariate_draws):
            z = np.insert(
                rng.multivariate_normal(np.zeros(p - 1), np.identity(p - 1), N),
                0,
                1.0,
                axis=1,
            )
            if covariate_draw == 0:
                projection = np.identity(N) - z @ np.linalg.inv(z.T @ z) @ z.T
            for k in EXPERIMENT_COUNTS:
                for tau in SUBJECT_SCALES:
                    draws = []
                    for _ in range(REPLICATIONS):
                        rand_allocation = random_allocation(N, k)
                        pb_allocation = random_pb(N, k)
                        sdr_direction = rng.multivariate_normal(np.zeros(N), np.identity(N))
                        sdr_direction = sdr_direction / np.linalg.norm(sdr_direction, ord=2)
                        sdr_random_state = random.getstate()
                        random.sample(range(N), k)  # Consume SDR's later column selection.
                        greedy_directions = []
                        for _ in range(k):
                            direction = rng.multivariate_normal(np.zeros(N), np.identity(N))
                            greedy_directions.append(direction / np.linalg.norm(direction, ord=2))
                        if covariate_draw == 0:
                            draws.append(
                                (
                                    rand_allocation,
                                    pb_allocation,
                                    sdr_direction,
                                    greedy_directions,
                                    sdr_random_state,
                                )
                            )
                    if covariate_draw == 0:
                        cases[case_name(p, k, tau)] = dict(
                            p=p,
                            K=k,
                            tau=tau,
                            Z=z,
                            projection=projection,
                            draws=draws,
                        )
    return cases


def metric_record(case, data, method, rep, allocation, status):
    """Calculate the three plotted metrics without rounding BP allocations."""
    k = data["K"]
    if allocation.shape != (N, k) or not np.isfinite(allocation).all():
        raise ValueError("Allocation has the wrong shape or non-finite entries")
    if np.max(np.abs(np.abs(allocation) - 1)) > SIGN_TOLERANCE:
        raise ValueError("Allocation is not within solver tolerance of -1/+1")
    precision = K_alloc_prec(data["projection"], allocation, [1.0] * k, data["tau"])
    if np.min(np.linalg.eigvalsh(precision)) <= 0:
        raise ValueError("Precision matrix is not positive definite")
    deff = float(np.linalg.det(precision) ** (1 / k))
    variance = np.linalg.inv(precision)
    if not np.isfinite([deff, variance[0, 0], variance[-1, -1]]).all():
        raise ValueError("Non-finite design metric")
    return dict(
        case_id=case,
        p=data["p"],
        K=k,
        tau=data["tau"],
        method=method,
        replicate=rep,
        d_efficiency=deff,
        var_first=float(variance[0, 0]),
        var_last=float(variance[-1, -1]),
        solver_status=status,
    )


def make_allocation(method, data, draw):
    """Apply one randomized method to its previously generated inputs."""
    rand_allocation, pb_allocation, sdr_direction, greedy_directions, sdr_random_state = draw
    if method == "RAND":
        return rand_allocation
    if method == "PB":
        return pb_allocation
    if method == "SDR":
        random.setstate(sdr_random_state)
        return approximation.SDPAllocation(
            data["projection"],
            sdr_direction,
            num_of_experiments=data["K"],
        )
    if method == "GREED-SDP":
        return hierarchy.decomp_K_experiment(
            data["projection"],
            greedy_directions,
            [1.0] * data["K"],
            data["tau"],
        )
    raise ValueError(f"Unknown randomized method: {method}")


def case_records(case, data, methods, replications, statuses):
    """Yield one metric row per allocation, followed by the single BP design."""
    randomized_methods = [method for method in methods if method != "GREED-BP"]
    for rep in range(replications):
        for method in randomized_methods:
            statuses.clear()
            allocation = make_allocation(method, data, data["draws"][rep])
            status = "|".join(dict.fromkeys(statuses)) or "not_applicable"
            yield metric_record(case, data, method, rep + 1, allocation, status)

    # BP has no sampling replication. Compute one design for each setting.
    if "GREED-BP" in methods:
        statuses.clear()
        allocation = hierarchy.decomp_K_experiment(
            data["projection"],
            [],
            [1.0] * data["K"],
            data["tau"],
            allocation_meth=1,
        )
        yield metric_record(
            case, data, "GREED-BP", 0, allocation, "|".join(dict.fromkeys(statuses))
        )


def run(inputs, cases, methods, replications, stream):
    """Apply experiment-specific solver controls and write completed rows."""
    statuses = []
    original_solve = cp.Problem.solve
    original_bp = hierarchy.integer_program

    def solve_sdp(problem, *positional, **kwargs):
        # P1_SDP always supplies mosek_params, including the original 50-second limit.
        kwargs["mosek_params"]["MSK_IPAR_NUM_THREADS"] = 1
        kwargs["verbose"] = False
        value = original_solve(problem, *positional, **kwargs)
        statuses.append(str(problem.status))
        if problem.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
            raise RuntimeError(f"SDP returned status {problem.status}")
        matrix = problem.variables()[0].value
        if matrix is None or not np.isfinite(matrix).all():
            raise RuntimeError("SDP returned no finite matrix")
        return value

    def solve_bp(matrix):
        # Isolate the native solver. A failed process stops the run without retries.
        with tempfile.TemporaryDirectory() as folder:
            source, target = Path(folder) / "matrix.npy", Path(folder) / "solution.npz"
            np.save(source, matrix)
            subprocess.run(
                [sys.executable, str(HERE / "bp_subproblem.py"), str(source), str(target)],
                check=True,
            )
            with np.load(target) as solution:
                statuses.append(str(solution["status"].item()))
                return solution["Y"], solution["X"]

    # Keep the historical method interfaces unchanged. Restore patches after this run.
    cp.Problem.solve = solve_sdp
    hierarchy.integer_program = solve_bp
    try:
        writer = csv.DictWriter(stream, fieldnames=OUTPUT_COLUMNS)
        writer.writeheader()
        for case in cases:
            for row in case_records(case, inputs[case], methods, replications, statuses):
                writer.writerow(row)
                stream.flush()
            print(f"Completed {case}", flush=True)
    finally:
        cp.Problem.solve = original_solve
        hierarchy.integer_program = original_bp


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=ROOT / "output/section4/design_metrics.csv",
        help="New result CSV. Existing files are not overwritten.",
    )
    parser.add_argument("--cases", nargs="+", choices=CASES, default=CASES)
    parser.add_argument("--methods", nargs="+", choices=METHODS, default=METHODS)
    parser.add_argument(
        "--replications",
        type=int,
        choices=range(1, REPLICATIONS + 1),
        default=REPLICATIONS,
        metavar=f"1..{REPLICATIONS}",
        help="First N saved draws per randomized method while BP runs once.",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    # Exclusive creation is the single check protecting an existing result file.
    with args.output.open("x", newline="") as stream:
        inputs = generate_inputs()
        run(inputs, args.cases, args.methods, args.replications, stream)
    print(f"Saved {args.output}")


if __name__ == "__main__":
    main()
