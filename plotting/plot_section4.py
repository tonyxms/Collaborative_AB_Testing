#!/usr/bin/env python3
"""Plot Section 4 Figures 2 and 3 from the complete saved simulation metrics."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import cbook
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator, ScalarFormatter
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
METHODS = ("RAND", "PB", "SDR", "GREED-SDP", "GREED-BP")
METHOD_LABELS = ("RAND", "PB", "SDR", "GREED\nSDP", "GREED\nBP")
METHOD_COLORS = ("#F8766D", "#7CAE00", "#00BFC4", "#C77CFF")
EXPERIMENT_COLORS = ("#5B9BD5", "#E69F00")
SETTINGS = [(p, k, tau) for p in (10, 70) for k in (4, 8) for tau in (0.25, 2.0)]
METRICS = ("d_efficiency", "var_first", "var_last")
SIZE_INCHES = (6.5, 7.3)
FONT_SIZES = {"ticks": 8.0, "legend": 8.5, "axis": 9.0, "panel_title": 9.0}


def upper_bound(k: int, tau: float) -> float:
    return 96 * (1 + tau**2 * (k - 1)) / (1 + k * tau**2)


def lower_bound(k: int, tau: float) -> float:
    return (1 / 96) * (1 + tau**2 / (1 + tau**2 * (k - 1)))


def read_metrics(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path, float_precision="round_trip")
    required = {"p", "K", "tau", "method", "replicate", *METRICS}
    missing = required - set(frame.columns)
    if missing:
        raise ValueError(f"Missing columns: {sorted(missing)}")
    if not np.isfinite(frame[["p", "K", "tau", "replicate", *METRICS]].to_numpy()).all():
        raise ValueError("Non-finite values in the plotting data.")
    observed = set(frame[["p", "K", "tau"]].itertuples(index=False, name=None))
    if observed != set(SETTINGS):
        raise ValueError(f"Expected exactly the eight Section 4 settings; found {sorted(observed)}")
    if set(frame["method"]) != set(METHODS):
        raise ValueError("The saved methods do not match the five Section 4 methods.")
    if frame.duplicated(["p", "K", "tau", "method", "replicate"]).any():
        raise ValueError("Duplicate method/replicate records.")
    if not (frame[list(METRICS)] > 0).all().all():
        raise ValueError("All three metrics must be strictly positive.")

    for p, k, tau in SETTINGS:
        subset = frame[(frame.p == p) & (frame.K == k) & (frame.tau == tau)]
        for method in METHODS:
            values = subset[subset.method == method]
            expected = {0} if method == "GREED-BP" else set(range(1, 101))
            if set(values.replicate) != expected:
                raise ValueError(f"Incomplete replications: p={p}, K={k}, tau={tau}, {method}")
    return frame


def box_statistics(values: np.ndarray) -> dict:
    return cbook.boxplot_stats(values, whis=1.5, autorange=False)[0]


def add_box(ax, stats: dict, position: float, width: float, color: str) -> None:
    ax.bxp(
        [stats],
        positions=[position],
        widths=width,
        patch_artist=True,
        manage_ticks=False,
        showfliers=True,
        shownotches=False,
        boxprops={"facecolor": color, "edgecolor": "#333333", "linewidth": 0.7},
        whiskerprops={"color": "#333333", "linewidth": 0.7},
        capprops={"color": "#333333", "linewidth": 0.7},
        medianprops={"color": "#222222", "linewidth": 1.0},
        flierprops={
            "marker": "o",
            "markersize": 2.0,
            "markerfacecolor": color,
            "markeredgecolor": "#333333",
            "markeredgewidth": 0.35,
            "linestyle": "none",
        },
    )


def style_axis(ax, index: int, p: int, k: int, tau: float, ylabel: str) -> None:
    tau_text = "0.25" if tau == 0.25 else "2"
    ax.set_title(
        rf"({chr(97 + index)})  $p={p},\ K={k},\ \tau={tau_text}$",
        loc="left",
        fontsize=FONT_SIZES["panel_title"],
        pad=3,
    )
    ax.set_xticks(range(1, 6), METHOD_LABELS)
    ax.set_xlim(0.5, 5.5)
    ax.set_ylabel(ylabel, fontsize=FONT_SIZES["axis"], labelpad=3)
    ax.tick_params(axis="both", labelsize=FONT_SIZES["ticks"], length=2.5, width=0.6, pad=2.5)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
    formatter = ScalarFormatter(useOffset=False)
    formatter.set_scientific(False)
    ax.yaxis.set_major_formatter(formatter)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#E5E5E5", linewidth=0.55)
    ax.grid(axis="x", visible=False)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#777777")
        ax.spines[side].set_linewidth(0.6)


def set_complete_limits(ax, values: np.ndarray, reference: float) -> None:
    minimum = min(float(np.min(values)), reference)
    maximum = max(float(np.max(values)), reference)
    span = max(maximum - minimum, 0.04 * maximum)
    ax.set_ylim(max(0.0, minimum - 0.09 * span), maximum + 0.10 * span)


def make_figure(frame: pd.DataFrame, kind: str):
    fig, axes = plt.subplots(4, 2, figsize=SIZE_INCHES)
    fig.subplots_adjust(
        left=0.09,
        right=0.995,
        bottom=0.05,
        top=0.975 if kind == "d_efficiency" else 0.94,
        wspace=0.25,
        hspace=0.45,
    )
    for index, ((p, k, tau), ax) in enumerate(zip(SETTINGS, axes.flat)):
        subset = frame[(frame.p == p) & (frame.K == k) & (frame.tau == tau)]
        if kind == "d_efficiency":
            for position, method in enumerate(METHODS[:-1], start=1):
                values = subset.loc[subset.method == method, "d_efficiency"].to_numpy()
                stats = box_statistics(values)
                add_box(ax, stats, position, 0.55, METHOD_COLORS[position - 1])
            value = float(subset.loc[subset.method == "GREED-BP", kind].iloc[0])
            ax.hlines(value, 4.75, 5.25, color="#333333", linewidth=1.5, zorder=4)
            reference = upper_bound(k, tau)
            all_values = subset[kind].to_numpy()
            ylabel = "D-efficiency"
        else:
            for position, method in enumerate(METHODS, start=1):
                for metric, offset, color in zip(
                    ("var_first", "var_last"), (-0.18, 0.18), EXPERIMENT_COLORS
                ):
                    values = subset.loc[subset.method == method, metric].to_numpy()
                    x = position + offset
                    if method == "GREED-BP":
                        value = float(values[0])
                        ax.hlines(value, x - 0.13, x + 0.13, color=color, linewidth=1.7, zorder=4)
                    else:
                        stats = box_statistics(values)
                        add_box(ax, stats, x, 0.29, color)
            reference = lower_bound(k, tau)
            all_values = subset[["var_first", "var_last"]].to_numpy().ravel()
            ylabel = "Variance"
        ax.axhline(reference, color="#444444", linestyle=(0, (4, 2.5)), linewidth=0.9, zorder=2)
        set_complete_limits(ax, all_values, reference)
        style_axis(ax, index, p, k, tau, ylabel)
    if kind == "variance":
        fig.legend(
            [
                Patch(facecolor=color, edgecolor="#333333", linewidth=0.7)
                for color in EXPERIMENT_COLORS
            ],
            [r"First ($j=1$)", r"Last ($j=K$)"],
            loc="upper center",
            bbox_to_anchor=(0.55, 0.997),
            ncol=2,
            frameon=False,
            fontsize=FONT_SIZES["legend"],
            handlelength=1.4,
            columnspacing=2.0,
        )
    return fig


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=ROOT / "results/section4/design_metrics.csv")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "output/figures")
    args = parser.parse_args()
    filenames = {
        2: "D_efficiency_n_96_outrep_0_combined.pdf",
        3: "Variances_n_96_outrep_0_combined.pdf",
    }
    frame = read_metrics(args.input)
    settings = {
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "mathtext.fontset": "dejavusans",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "pdf.use14corefonts": False,
        "figure.dpi": 150,
        "savefig.bbox": None,
        "axes.unicode_minus": True,
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with plt.rc_context(settings):
        for number, kind in ((2, "d_efficiency"), (3, "variance")):
            fig = make_figure(frame, kind)
            fig.savefig(
                args.output_dir / filenames[number],
                format="pdf",
                bbox_inches=None,
                metadata={"Title": f"Section 4 Figure {number}"},
            )
            plt.close(fig)
    print(f"Created Figures 2 and 3 from {len(frame)} validated records.")


if __name__ == "__main__":
    main()
