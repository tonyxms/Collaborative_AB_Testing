#!/usr/bin/env python3
"""Redraw the six manuscript figures from saved replication-level results."""

import argparse
from pathlib import Path
import shutil
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog="Relative paths are resolved from the current working directory.",
    )
    parser.add_argument(
        "--only",
        choices=("all", "section4", "section5_deff", "section5_l2"),
        default="all",
        help="Figure group to redraw (default: all six figures).",
    )
    parser.add_argument(
        "--results-dir",
        type=Path,
        default=root / "results",
        help="Read result tables from experiment subfolders in this directory (default: results/ in the repository).",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=root / "output/figures",
        help="Generated PDFs replace existing files here (default: repository output/figures/).",
    )
    args = parser.parse_args()
    commands = []
    if args.only in ("all", "section4"):
        commands.append(
            [
                sys.executable,
                str(root / "plotting/plot_section4.py"),
                "--input",
                str(args.results_dir / "section4/design_metrics.csv"),
                "--output-dir",
                str(args.output_dir),
            ]
        )
    if args.only != "section4":
        rscript = shutil.which("Rscript")
        if rscript is None:
            parser.error(
                "Rscript is required for the case-study figures. "
                "Use --only section4 for Python-only plotting. See README.md."
            )
        if args.only in ("all", "section5_deff"):
            commands.append(
                [
                    rscript,
                    "--vanilla",
                    str(root / "plotting/plot_section5_deff.R"),
                    str(args.results_dir / "section5_deff/case_study_d_efficiency_all_runs.csv"),
                    str(args.output_dir),
                ]
            )
        if args.only in ("all", "section5_l2"):
            commands.append(
                [
                    rscript,
                    "--vanilla",
                    str(root / "plotting/plot_section5_l2.R"),
                    str(args.results_dir / "section5_l2/replication_metrics.csv"),
                    str(args.output_dir),
                ]
            )
    for command in commands:
        result = subprocess.run(command)
        if result.returncode:
            sys.exit(result.returncode)


if __name__ == "__main__":
    main()
