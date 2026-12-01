"""Reproduce the four diagnostic snapshots and the membrane overlay."""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from config_interior import DIAGNOSTIC_GRID, DIAGNOSTIC_TIMES, LEVELS, SUITE_DIR, run_name
from plot_manuscript_figures import read_eulerian_bin, read_interface_dat


def read_eulerian_field(path):
    nx, ny, u, idf = read_eulerian_bin(path)
    cells = np.s_[2:nx + 2, 2:ny + 2]
    return u[cells].T, idf[cells].T


def plot_snapshots(run_dir, out_dir, dt, steps):
    xmin, xmax, ymin, ymax = -1.0, 1.0, -1.0, 1.0
    fig, axes = plt.subplots(2, 2, figsize=(8, 8), sharex=True, sharey=True)
    axes_flat = axes.flatten()

    # Share color limits across all interior snapshots.
    u_min, u_max = float('inf'), float('-inf')
    for step in steps:
        bin_file = run_dir / f"eulerian_field_{step:04d}.bin"
        u, idf = read_eulerian_field(bin_file)
        u_interior = np.where(idf == 1, u, np.nan)
        u_min = min(u_min, np.nanmin(u_interior))
        u_max = max(u_max, np.nanmax(u_interior))

    for i, step in enumerate(steps):
        ax = axes_flat[i]
        bin_file = run_dir / f"eulerian_field_{step:04d}.bin"
        dat_file = run_dir / f"interface_data_{step:04d}.dat"
        u, idf = read_eulerian_field(bin_file)

        # Mask exterior (idf = -1)
        u_masked = np.ma.masked_where(idf == -1, u)
        im = ax.imshow(u_masked, extent=[xmin, xmax, ymin, ymax], origin='lower', cmap='viridis', vmin=u_min, vmax=u_max)

        if dat_file.is_file():
            ix, iy = read_interface_dat(dat_file)
            ax.plot(np.append(ix, ix[0]), np.append(iy, iy[0]), 'w-', linewidth=1.5)

        ax.set_aspect('equal')
        if i >= 2: ax.set_xlabel("$x$")
        if i % 2 == 0: ax.set_ylabel("$y$")
        ax.text(0.05, 0.95, f"$t={step*dt:.1f}$", transform=ax.transAxes, verticalalignment='top', fontweight='bold', color='white', bbox=dict(boxstyle='round', facecolor='black', alpha=0.5))

    fig.subplots_adjust(right=0.9, wspace=0.1, hspace=0.1)
    cbar = fig.colorbar(im, cax=fig.add_axes([0.92, 0.15, 0.02, 0.7]))
    cbar.set_label("$c_h$")
    fig.savefig(out_dir / "solution_snapshots.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_membrane_overlay(run_dir, out_dir, dt, steps):
    colors = ["#0072B2", "#D55E00", "#009E73", "#CC79A7"]
    linestyles = ["-", "--", "-.", ":"]

    positions = []
    fig, ax = plt.subplots(figsize=(6, 6))
    for step, color, linestyle in zip(steps, colors, linestyles):
        xy = np.loadtxt(run_dir / f"interface_data_{step:04d}.dat", usecols=(0, 1))
        positions.append((step, step * dt, xy[:, 0].max(), xy[:, 0].min()))
        xy = np.vstack((xy, xy[0]))  # Close the periodic membrane.
        ax.plot(
            xy[:, 0], xy[:, 1],
            color=color, linestyle=linestyle, linewidth=2,
            label=rf"$\Gamma(t),\ t={step * dt:.1f}$",
        )

    ax.set(xlabel="$x$", ylabel="$y$", xlim=(-1, 1), ylim=(-1, 1))
    ax.set_aspect("equal")
    ax.legend(loc="upper right", fontsize=10)
    fig.tight_layout()
    coordinates_file = out_dir / "membrane_head_tail.csv"
    with coordinates_file.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["step", "time", "head_x_max", "tail_x_min"])
        writer.writerows(positions)
    print(f"Saved: {coordinates_file}")
    for extension in ("png", "pdf"):
        output = out_dir / f"membrane_overlay.{extension}"
        fig.savefig(output, dpi=200, bbox_inches="tight")
        print(f"Saved: {output}")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path.cwd(),
                        help="directory containing conv_simultaneous")
    parser.add_argument("--output-dir", type=Path, default=Path("diag_plots"))
    args = parser.parse_args()
    run_dir = args.data_dir / SUITE_DIR / run_name(DIAGNOSTIC_GRID)
    if not run_dir.is_dir():
        parser.error(f"the diagnostic figures require N={DIAGNOSTIC_GRID} data in {run_dir}")

    dt = LEVELS[DIAGNOSTIC_GRID]
    steps = [round(t / dt) for t in DIAGNOSTIC_TIMES]
    args.output_dir.mkdir(parents=True, exist_ok=True)
    plot_snapshots(run_dir, args.output_dir, dt, steps)
    plot_membrane_overlay(run_dir, args.output_dir, dt, steps)


if __name__ == "__main__":
    main()
