#!/usr/bin/env python3
"""Summarize and plot linear solver iteration metrics from iteration_metrics.csv."""

import argparse
import csv
from pathlib import Path

import matplotlib
import numpy as np


def _load_metrics(filepath: Path) -> list[dict[str, float]]:
    with filepath.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        rows = []
        for row in reader:
            rows.append({
                "time_begin": float(row["time_begin"]),
                "non_lin_iter": int(float(row["non_lin_iter"])),
                "lin_sol_iter": int(float(row["lin_sol_iter"])),
            })
    return rows


def analyze_convergence(output_dir: str, show: bool = True) -> None:
    if not show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out_path = Path(output_dir)
    filepath = out_path / "iteration_metrics.csv"
    if not filepath.exists():
        raise FileNotFoundError(f"Missing data file: {filepath}")

    rows = _load_metrics(filepath)
    if not rows:
        print(f"No rows found in {filepath}")
        return

    lin_iters = np.array([r["lin_sol_iter"] for r in rows], dtype=float)
    q25, q50, q75, q95 = np.percentile(lin_iters, [25, 50, 75, 95])
    print("--- Linear Solver Iterations Statistics ---")
    print(f"count : {len(lin_iters)}")
    print(f"mean  : {lin_iters.mean():.2f}")
    print(f"std   : {lin_iters.std(ddof=1) if len(lin_iters) > 1 else 0.0:.2f}")
    print(f"min   : {lin_iters.min():.0f}")
    print(f"25%   : {q25:.2f}")
    print(f"50%   : {q50:.2f}")
    print(f"75%   : {q75:.2f}")
    print(f"max   : {lin_iters.max():.0f}")

    spikes = [r for r in rows if r["lin_sol_iter"] > q95]
    print(f"\nTime steps experiencing > {q95:.1f} iterations:")
    if spikes:
        for r in spikes:
            print(
                f"  t={r['time_begin']:.6g}  non_lin_iter={r['non_lin_iter']}"
                f"  lin_sol_iter={r['lin_sol_iter']}"
            )
    else:
        print("  (none)")
    print("Total number of iterations:", int(lin_iters.sum()))

    fig, ax = plt.subplots(figsize=(10, 6))
    ax.hist(lin_iters, bins="auto", color="steelblue", edgecolor="white", alpha=0.85)
    ax.set_title(
        f"Distribution of Linear Solver Iterations\n"
        f"Total iterations: {int(lin_iters.sum())}"
    )
    ax.set_xlabel("Linear Solver Iterations")
    ax.set_ylabel("Frequency (Count)")
    ax.grid(axis="y", alpha=0.75)

    fig.tight_layout()
    fig.savefig(out_path / "iteration_histogram.png", dpi=300)
    if show:
        plt.show()
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Analyze linear solver iterations from iteration_metrics.csv."
    )
    parser.add_argument(
        "--dir",
        "-d",
        default="output",
        help="Simulation output directory containing iteration_metrics.csv (default: output)",
    )
    parser.add_argument(
        "--no-show",
        action="store_true",
        help="Save iteration_histogram.png without opening an interactive window",
    )
    args = parser.parse_args()
    analyze_convergence(args.dir, show=not args.no_show)


if __name__ == "__main__":
    main()
