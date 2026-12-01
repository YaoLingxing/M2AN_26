"""Reproduce the star-shaped exterior figures in diag_plots."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from config_exterior import DIAGNOSTIC_GRID, DIAGNOSTIC_TIMES, LEVELS, SUITE_DIR, SUMMARY_FILE, run_name

COLORS   = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd"]
MARKERS  = ["o", "s", "^", "D", "v"]
LINESTYLES = ["-", "--", "-.", ":", (0,(3,1,1,1))]

def label_N(nx):
    return f"$N={nx}$"

def fit_rate(h, E):
    """Fit log E = p*log h + const via least squares."""
    mask = np.isfinite(E) & (E > 0)
    if mask.sum() < 2:
        return np.nan
    p = np.polyfit(np.log(h[mask]), np.log(E[mask]), 1)
    return p[0]

def save_diagnostic(fig, out_dir, name):
    pdf = out_dir / f"{name}.pdf"
    fig.savefig(pdf, bbox_inches="tight")
    fig.savefig(out_dir / f"{name}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {pdf}")


def plot_gmres(runs, out_dir):
    fig, ax = plt.subplots(figsize=(6, 4))

    for idx, run in enumerate(runs):
        nx      = run["nx"]
        dt      = run["dt"]
        run_dir = run["data_dir"]
        fpath = run_dir / "gmres_iterations.txt"
        if not fpath.is_file():
            print(f"  [skip] {fpath} not found")
            continue
        data = np.loadtxt(fpath, skiprows=1)
        if data.ndim == 1:
            data = data[np.newaxis, :]

        # Use dt from summary to ensure correct scaling of the time axis
        iter_arr = data[:, 1]
        t_arr    = np.arange(1, len(iter_arr) + 1) * dt

        ax.plot(t_arr, iter_arr,
                color=COLORS[idx % len(COLORS)],
                linestyle=LINESTYLES[idx % len(LINESTYLES)],
                marker=MARKERS[idx % len(MARKERS)],
                markersize=4,
                linewidth=1.2,
                label=label_N(nx))

    ax.set_xlabel("$t$")
    ax.set_ylabel("GMRES iters.")
    ax.legend(fontsize=9)
    ax.grid(True, linestyle=":", alpha=0.5)
    fig.tight_layout()
    save_diagnostic(fig, out_dir, "gmres_iters_vs_t")


def plot_error_vs_h(runs, out_dir):

    h_vals       = []
    E_omega_inf  = []   # max over time of Eulerian max error
    E_gamma_inf  = []   # max over time of Lagrangian value max error

    for run in runs:
        h = 1.0 / run["nx"]          # h = 1/N for unit-like domain
        h_vals.append(h)

        eul_maxes = []
        lag_maxes = []
        for t, errs in run["errors"].items():
            eul = errs.get("eulerian")
            lag = errs.get("lagrangian_value")
            if eul:
                eul_maxes.append(eul["max"])
            if lag:
                lag_maxes.append(lag["max"])

        E_omega_inf.append(max(eul_maxes) if eul_maxes else np.nan)
        E_gamma_inf.append(max(lag_maxes) if lag_maxes else np.nan)

    h_arr = np.array(h_vals)
    E_omega = np.array(E_omega_inf)
    E_gamma = np.array(E_gamma_inf)

    rate_omega = fit_rate(h_arr, E_omega)
    rate_gamma = fit_rate(h_arr, E_gamma)

    fig, ax = plt.subplots(figsize=(5, 4))

    ax.loglog(h_arr, E_omega, "o-", color="#1f77b4", linewidth=1.5, markersize=6,
              label=f"$E_{{\\Omega,\\infty}}$ (rate $\\approx {rate_omega:.2f}$)")
    ax.loglog(h_arr, E_gamma, "s--", color="#d62728", linewidth=1.5, markersize=6,
              label=f"$E_{{\\Gamma,\\infty}}$ (rate $\\approx {rate_gamma:.2f}$)")

    # Reference lines
    h_ref = np.array([h_arr[0], h_arr[-1]])
    for order, ls, alpha in [(1, ":", 0.4), (2, "-.", 0.4)]:
        ref = E_omega[0] * (h_ref / h_arr[0])**order
        ax.loglog(h_ref, ref, color="gray", linestyle=ls, alpha=alpha,
                  label=f"$O(h^{order})$")

    ax.set_xlabel("$h$")
    ax.set_ylabel("$E_\\infty$")
    ax.legend(fontsize=8)
    ax.grid(True, which="both", linestyle=":", alpha=0.4)
    fig.tight_layout()
    save_diagnostic(fig, out_dir, "spacetime_max_error_vs_h")


def plot_error_vs_t(runs, out_dir):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=False)

    for idx, run in enumerate(runs):
        nx   = run["nx"]
        ts   = sorted(run["errors"].keys())
        t_   = np.array([float(t) for t in ts])
        eul_max = np.array([run["errors"][t].get("eulerian", {}).get("max", np.nan) for t in ts])
        lag_max = np.array([run["errors"][t].get("lagrangian_value", {}).get("max", np.nan) for t in ts])

        kw = dict(color=COLORS[idx % len(COLORS)],
                  linestyle=LINESTYLES[idx % len(LINESTYLES)],
                  marker=MARKERS[idx % len(MARKERS)],
                  markersize=4, linewidth=1.2, label=label_N(nx))

        axes[0].semilogy(t_, eul_max, **kw)
        axes[1].semilogy(t_, lag_max, **kw)

    axes[0].set_xlabel("$t$")
    axes[0].set_ylabel("$\\ell^\\infty$ error  ($E_{\\Omega}$)")
    axes[0].legend(fontsize=8)
    axes[0].grid(True, linestyle=":", alpha=0.5)

    axes[1].set_xlabel("$t$")
    axes[1].set_ylabel("$\\ell^\\infty$ error  ($E_{\\Gamma}$)")
    axes[1].legend(fontsize=8)
    axes[1].grid(True, linestyle=":", alpha=0.5)

    fig.tight_layout()
    save_diagnostic(fig, out_dir, "error_vs_t_by_grid")


def plot_error_at_selected_times(runs, out_dir, h):
    # collect all available target times
    all_times = sorted({float(t) for r in runs for t in r["errors"].keys()})
    # pick ~4 representative times spread over [0,2]
    n_sel = 4
    sel_idx   = np.round(np.linspace(0, len(all_times)-1, n_sel)).astype(int)
    sel_times = [all_times[i] for i in sel_idx]

    time_colors = plt.cm.viridis(np.linspace(0.1, 0.9, n_sel))

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))

    for ti, tval in enumerate(sel_times):
        # find closest key in each run
        def find_err(run, metric):
            # find closest matching key
            best = min(run["errors"].keys(), key=lambda k: abs(float(k) - tval))
            return run["errors"][best].get(metric, {})

        eul = np.array([find_err(r, "eulerian").get("max", np.nan) for r in runs])
        lag = np.array([find_err(r, "lagrangian_value").get("max", np.nan) for r in runs])

        rate_e = fit_rate(h, eul)
        rate_l = fit_rate(h, lag)

        kw = dict(color=time_colors[ti], marker="o", markersize=5, linewidth=1.3)
        axes[0].loglog(h, eul, label=f"$t={tval:.1f}$ (r={rate_e:.2f})", **kw)
        axes[1].loglog(h, lag, label=f"$t={tval:.1f}$ (r={rate_l:.2f})", **kw)

    # reference lines
    h_ref = np.array([h[0]*1.5, h[-1]*0.8])
    for order, ls in [(1, ":"), (2, "--")]:
        ref_val = runs[0]["errors"][list(runs[0]["errors"].keys())[0]].get("eulerian", {}).get("max", 1e-3)
        ref = ref_val * (h_ref / h[0])**order
        for ax in axes:
            ax.loglog(h_ref, ref, color="gray", linestyle=ls, alpha=0.4,
                      label=f"$O(h^{order})$" if ax is axes[0] else None)

    for ax, ylabel in zip(axes, ["$\\ell^\\infty$ error  ($E_{\\Omega}$)",
                                   "$\\ell^\\infty$ error  ($E_{\\Gamma}$)"]):
        ax.set_xlabel("$h$")
        ax.set_ylabel(ylabel)
        ax.legend(fontsize=7)
        ax.grid(True, which="both", linestyle=":", alpha=0.4)

    fig.tight_layout()
    save_diagnostic(fig, out_dir, "error_vs_h_multitimes")


def read_eulerian_field(path):
    """Read the saved cell values and mask, excluding the ghost layers."""
    with path.open("rb") as stream:
        nx, ny = np.fromfile(stream, dtype=np.int32, count=2)
        shape = (ny + 3, nx + 3)
        count = shape[0] * shape[1]
        u = np.fromfile(stream, dtype=np.float64, count=count).reshape(shape)
        idf = np.fromfile(stream, dtype=np.int32, count=count).reshape(shape)
    cells = np.s_[2:ny + 2, 2:nx + 2]
    return u[cells], idf[cells]


def plot_snapshots(run_dir, out_dir, dt):
    xmin, xmax, ymin, ymax = -1.0, 1.0, -1.0, 1.0
    steps = [round(t / dt) for t in DIAGNOSTIC_TIMES]
    fig, axes = plt.subplots(2, 2, figsize=(8, 8), sharex=True, sharey=True)
    axes_flat = axes.flatten()

    # Find common color limits for consistency (masking interior)
    u_min, u_max = float('inf'), float('-inf')
    for step in steps:
        bin_file = run_dir / f"frun_eulerian_field_{step:04d}.bin"
        u, idf = read_eulerian_field(bin_file)
        # Exterior variables: mask where idf == 1
        u_exterior = np.where(idf == -1, u, np.nan)
        u_min = min(u_min, np.nanmin(u_exterior))
        u_max = max(u_max, np.nanmax(u_exterior))

    for i, step in enumerate(steps):
        ax = axes_flat[i]
        time = step * dt

        bin_file = run_dir / f"frun_eulerian_field_{step:04d}.bin"
        dat_file = run_dir / f"frun_interface_data_{step:04d}.dat"

        u, idf = read_eulerian_field(bin_file)

        # Mask interior (idf=1)
        u_masked = np.ma.masked_where(idf == 1, u)

        extent = [xmin, xmax, ymin, ymax]
        im = ax.imshow(u_masked, extent=extent, origin='lower', cmap='viridis', vmin=u_min, vmax=u_max)

        if dat_file.is_file():
            ix, iy = np.loadtxt(dat_file, usecols=(0, 1), unpack=True)
            ax.plot(np.append(ix, ix[0]), np.append(iy, iy[0]), 'w-', linewidth=1.5)

        ax.set_aspect('equal')
        if i >= 2: ax.set_xlabel("$x$")
        if i % 2 == 0: ax.set_ylabel("$y$")
        ax.set_xlim(xmin, xmax)
        ax.set_ylim(ymin, ymax)
        ax.text(0.05, 0.95, f"$t={time:.1f}$", transform=ax.transAxes,
                verticalalignment='top', fontweight='bold', color='white',
                bbox=dict(boxstyle='round', facecolor='black', alpha=0.5))

    # Add colorbar
    fig.subplots_adjust(right=0.9, wspace=0.1, hspace=0.1)
    cax = fig.add_axes([0.92, 0.15, 0.02, 0.7])
    cbar = fig.colorbar(im, cax=cax)
    cbar.set_label("$c_h$")

    path = out_dir / "solution_snapshots.png"
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path.cwd(),
                        help="directory containing conv_simultaneous")
    parser.add_argument("--output-dir", type=Path, default=Path("diag_plots"))
    args = parser.parse_args()

    with (args.data_dir / SUITE_DIR / SUMMARY_FILE).open() as stream:
        runs = sorted((run for run in json.load(stream) if run is not None),
                      key=lambda run: run["nx"])
    for run in runs:
        run["data_dir"] = args.data_dir / run["data_dir"]

    args.output_dir.mkdir(parents=True, exist_ok=True)
    plot_gmres(runs, args.output_dir)
    plot_error_vs_h(runs, args.output_dir)
    plot_error_vs_t(runs, args.output_dir)
    h = np.array([1.0 / run["nx"] for run in runs])
    plot_error_at_selected_times(runs, args.output_dir, h)

    if any(run["nx"] == DIAGNOSTIC_GRID for run in runs):
        plot_snapshots(args.data_dir / SUITE_DIR / run_name(DIAGNOSTIC_GRID),
                       args.output_dir, LEVELS[DIAGNOSTIC_GRID])
    else:
        print(f"Solution snapshots require N={DIAGNOSTIC_GRID} data.")


if __name__ == "__main__":
    main()
