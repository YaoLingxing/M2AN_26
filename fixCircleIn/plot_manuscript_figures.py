"""Reproduce the five manuscript figures for the moving circular interior."""

import argparse
import glob
import json
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import ticker
import numpy as np

from config_interior import SUITE_DIR, SUMMARY_FILE

# ── domain ─────────────────────────────────────────────────────────────────
XMIN, XMAX = -1.0, 1.0
YMIN, YMAX = -1.0, 1.0

# ── style ──────────────────────────────────────────────────────────────────
COLORS     = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd"]
MARKERS    = ["o", "s", "^", "D", "v"]
LINESTYLES = ["-", "--", "-.", ":", (0, (3, 1, 1, 1))]

FIGURE_STYLE = {
    "font.family": "serif",
    "font.size": 10,
    "axes.labelsize": 11,
    "legend.fontsize": 8,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 150,
}


def label_N(nx):
    return f"$N={nx}$"


# ── binary I/O (matches simulation_utils.f90) ─────────────────────────────
def read_eulerian_bin(filepath):
    """Read Eulerian field binary: nx, ny, u(-1:nx+1,-1:ny+1), idf(-1:nx+1,-1:ny+1)."""
    with open(filepath, "rb") as f:
        nx = np.fromfile(f, dtype=np.int32, count=1)[0]
        ny = np.fromfile(f, dtype=np.int32, count=1)[0]
        count = (nx + 3) * (ny + 3)
        u   = np.fromfile(f, dtype=np.float64, count=count).reshape((nx + 3, ny + 3), order="F")
        idf = np.fromfile(f, dtype=np.int32,   count=count).reshape((nx + 3, ny + 3), order="F")
    return nx, ny, u, idf


def read_interface_dat(filepath):
    """Read interface ASCII data: x, y, nx, ny per marker point."""
    data = np.loadtxt(filepath)
    return data[:, 0], data[:, 1]   # x, y


# ═══════════════════════════════════════════════════════════════════════════
# FIGURE 1: Multi-time solution snapshots
# ─────────────────────────────────────────────────────────────────────────
# Use the finest-grid run that has saved field data.
# Show representative times including near-initial and later times.
# ═══════════════════════════════════════════════════════════════════════════
def make_snapshots(runs, out_dir):
    """Plot multi-time solution snapshots from the finest available run."""
    # Find finest run with saved binary data
    for run in reversed(runs):
        data_dir = run["data_dir"]
        eul_files = sorted(glob.glob(os.path.join(data_dir, "eulerian_field_*.bin")))
        if eul_files:
            chosen_run = run
            break
    else:
        print("No Eulerian field data found for snapshot plots.")
        return

    data_dir = chosen_run["data_dir"]
    dt       = chosen_run["dt"]

    eul_files = sorted(glob.glob(os.path.join(data_dir, "eulerian_field_*.bin")))

    # Build step -> time mapping
    step_time_pairs = []
    for ef in eul_files:
        step = int(os.path.basename(ef).replace("eulerian_field_", "").replace(".bin", ""))
        t = step * dt
        step_time_pairs.append((step, t, ef))

    # Pick representative times: spread across simulation
    n_panels = min(6, len(step_time_pairs))
    if n_panels < 2:
        print("Not enough snapshots for multi-panel figure.")
        return

    # Select evenly-spaced indices
    indices = np.linspace(0, len(step_time_pairs) - 1, n_panels, dtype=int)
    selected = [step_time_pairs[i] for i in indices]

    # First pass: determine global color limits
    vmin_global, vmax_global = np.inf, -np.inf
    for step, t, ef in selected:
        nx_g, ny_g, u, idf = read_eulerian_bin(ef)
        u_masked = np.where(idf == 1, u, np.nan)
        vmin_global = min(vmin_global, np.nanmin(u_masked))
        vmax_global = max(vmax_global, np.nanmax(u_masked))

    # Make symmetric color range if data crosses zero
    if vmin_global < 0 and vmax_global > 0:
        vlim = max(abs(vmin_global), abs(vmax_global))
        vmin_global, vmax_global = -vlim, vlim
        cmap = "RdBu_r"
    else:
        cmap = "viridis"

    ncols = 3
    nrows = (n_panels + ncols - 1) // ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=(4.0 * ncols, 3.5 * nrows),
                              squeeze=False)

    for idx, (step, t, ef) in enumerate(selected):
        ax = axes[idx // ncols][idx % ncols]
        nx_g, ny_g, u, idf = read_eulerian_bin(ef)

        dx = (XMAX - XMIN) / nx_g
        dy = (YMAX - YMIN) / ny_g
        x_eul = XMIN + (np.arange(nx_g + 3) - 1.5) * dx
        y_eul = YMIN + (np.arange(ny_g + 3) - 1.5) * dy
        X, Y = np.meshgrid(x_eul, y_eul, indexing="ij")

        u_masked = np.ma.masked_where(idf != 1, u)

        pcm = ax.pcolormesh(X, Y, u_masked, cmap=cmap, shading="auto",
                            vmin=vmin_global, vmax=vmax_global, rasterized=True)

        # Overlay interface Γ(t)
        ifc_path = os.path.join(data_dir, f"interface_data_{step:04d}.dat")
        if os.path.isfile(ifc_path):
            ix, iy = read_interface_dat(ifc_path)
            # Close the curve for plotting
            ix = np.append(ix, ix[0])
            iy = np.append(iy, iy[0])
            ax.plot(ix, iy, "k-", linewidth=1.0)

        ax.set_xlabel("$x$")
        ax.set_ylabel("$y$")
        ax.set_aspect("equal")
        ax.set_xlim(XMIN, XMAX)
        ax.set_ylim(YMIN, YMAX)

        # Panel label
        ax.text(0.03, 0.95, f"$t={t:.2f}$", transform=ax.transAxes,
                fontsize=9, va="top", ha="left",
                bbox=dict(facecolor="white", alpha=0.8, edgecolor="none", pad=1))

    # Hide unused panels
    for idx in range(n_panels, nrows * ncols):
        axes[idx // ncols][idx % ncols].set_visible(False)

    # Shared colorbar
    fig.subplots_adjust(right=0.88, hspace=0.30, wspace=0.30)
    cbar_ax = fig.add_axes([0.90, 0.15, 0.02, 0.70])
    cb = fig.colorbar(pcm, cax=cbar_ax)
    cb.set_label("$c_h$")

    outpath = os.path.join(out_dir, "solution_snapshots.pdf")
    fig.savefig(outpath, bbox_inches="tight")
    fig.savefig(outpath.replace(".pdf", ".png"), dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {outpath}")


# ═══════════════════════════════════════════════════════════════════════════
# FIGURE 2: GMRES iteration counts vs t
# ═══════════════════════════════════════════════════════════════════════════
def make_gmres_plot(runs, out_dir):
    fig, ax = plt.subplots(figsize=(6, 3.5))

    for idx, run in enumerate(runs):
        nx_val  = run["nx"]
        dt      = run["dt"]
        run_dir = run["data_dir"]
        fpath   = os.path.join(run_dir, "gmres_iterations.txt")
        if not os.path.isfile(fpath):
            continue

        data = np.loadtxt(fpath, skiprows=1)
        if data.ndim == 1:
            data = data[np.newaxis, :]

        raw_t    = data[:, 0]
        iter_col = data[:, 1]

        # Some GMRES files have a stale prefix from a previous run.
        # Detect the valid segment: find the last point where raw time
        # drops to near dt (the first step of the new run).
        # The stale prefix has large/wrapped time values.
        if len(raw_t) > 1:
            # Look for the last index where the time jumps backwards
            # by more than 50% of the current value
            for start_idx in range(len(raw_t) - 1, 0, -1):
                if raw_t[start_idx] < raw_t[start_idx - 1] and \
                   raw_t[start_idx] < 0.5 * raw_t[start_idx - 1]:
                    iter_col = iter_col[start_idx:]
                    break

        iter_arr = iter_col.astype(int)

        # Always reconstruct time from dt to avoid Fortran format-width issues
        t_arr = np.arange(1, len(iter_arr) + 1) * dt

        # Thin markers for runs with many steps
        markevery = max(1, len(t_arr) // 20)

        ax.plot(t_arr, iter_arr,
                color=COLORS[idx % len(COLORS)],
                linestyle=LINESTYLES[idx % len(LINESTYLES)],
                marker=MARKERS[idx % len(MARKERS)],
                markersize=4, markevery=markevery,
                linewidth=1.0,
                label=label_N(nx_val))

    ax.set_xlabel("$t$")
    ax.set_ylabel("GMRES iters.")
    ax.legend(fontsize=8)
    ax.yaxis.set_major_locator(ticker.MaxNLocator(integer=True))
    ax.grid(True, linestyle=":", alpha=0.5)

    outpath = os.path.join(out_dir, "gmres_iters_vs_t.pdf")
    fig.savefig(outpath, bbox_inches="tight")
    fig.savefig(outpath.replace(".pdf", ".png"), dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {outpath}")


# ═══════════════════════════════════════════════════════════════════════════
# FIGURE 3: Space-time max errors vs h  (Option A — preferred)
#
# E_{Ω,∞} = max over time of max Eulerian error
# E_{Γ,∞} = max over time of max Lagrangian-value error
# ═══════════════════════════════════════════════════════════════════════════
def fit_rate(h, E):
    mask = np.isfinite(E) & (E > 0)
    if mask.sum() < 2:
        return np.nan
    return np.polyfit(np.log(h[mask]), np.log(E[mask]), 1)[0]


def make_error_vs_h(runs, out_dir):
    h_vals, E_omega, E_gamma = [], [], []

    for run in runs:
        h_vals.append(1.0 / run["nx"])

        eul_maxes = []
        lag_maxes = []
        for t_key, errs in run["errors"].items():
            eul = errs.get("eulerian", {})
            lag = errs.get("lagrangian_value", {})
            if "max" in eul:
                eul_maxes.append(eul["max"])
            if "max" in lag:
                lag_maxes.append(lag["max"])

        E_omega.append(np.nanmax(eul_maxes) if eul_maxes else np.nan)
        E_gamma.append(np.nanmax(lag_maxes) if lag_maxes else np.nan)

    h_arr = np.array(h_vals)
    E_o   = np.array(E_omega)
    E_g   = np.array(E_gamma)

    rate_o = fit_rate(h_arr, E_o)
    rate_g = fit_rate(h_arr, E_g)

    fig, ax = plt.subplots(figsize=(5, 4))
    ax.loglog(h_arr, E_o, "o-",  color=COLORS[0], markersize=6, linewidth=1.2,
              label=f"$E_{{\\Omega,\\infty}}$ (rate $\\approx {rate_o:.2f}$)")
    ax.loglog(h_arr, E_g, "s--", color=COLORS[3], markersize=6, linewidth=1.2,
              label=f"$E_{{\\Gamma,\\infty}}$ (rate $\\approx {rate_g:.2f}$)")

    # Reference slopes
    h_ref = np.array([h_arr.min(), h_arr.max()])
    for order, ls, lbl in [(1, ":", "$O(h)$"), (2, "-.", "$O(h^2)$")]:
        scale = E_o[0] * (h_ref / h_arr[0]) ** order
        ax.loglog(h_ref, scale, color="gray", linestyle=ls, alpha=0.45,
                  linewidth=0.9, label=lbl)

    ax.set_xlabel("$h$")
    ax.set_ylabel("$E_\\infty$")
    ax.legend(fontsize=8)
    ax.grid(True, which="both", linestyle=":", alpha=0.4)

    outpath = os.path.join(out_dir, "spacetime_max_error_vs_h.pdf")
    fig.savefig(outpath, bbox_inches="tight")
    fig.savefig(outpath.replace(".pdf", ".png"), dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {outpath}")
    print(f"    E_{{Ω,∞}} rate ≈ {rate_o:.3f}")
    print(f"    E_{{Γ,∞}} rate ≈ {rate_g:.3f}")


# ═══════════════════════════════════════════════════════════════════════════
# FIGURE 4: Error vs t at each refinement level
# ═══════════════════════════════════════════════════════════════════════════
def make_error_vs_t(runs, out_dir):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=False)

    for idx, run in enumerate(runs):
        nx   = run["nx"]
        ts   = sorted(run["errors"].keys(), key=float)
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
    outpath = os.path.join(out_dir, "error_vs_t_by_grid.pdf")
    fig.savefig(outpath, bbox_inches="tight")
    fig.savefig(outpath.replace(".pdf", ".png"), dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {outpath}")


# ═══════════════════════════════════════════════════════════════════════════
# FIGURE 5: Log-log error vs h at selected times (Option B, multi-time)
# ═══════════════════════════════════════════════════════════════════════════
def make_error_vs_h_multitimes(runs, out_dir):
    all_times = sorted({float(t) for r in runs for t in r["errors"].keys()})
    if not all_times:
        return
    n_sel = 4
    sel_idx = np.round(np.linspace(0, len(all_times)-1, min(n_sel, len(all_times)))).astype(int)
    sel_times = [all_times[i] for i in sel_idx]

    time_colors = plt.cm.viridis(np.linspace(0.1, 0.9, n_sel))
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    h_arr = np.array([1.0/r["nx"] for r in runs])

    for ti, tval in enumerate(sel_times):
        def find_err(run, metric):
            if not run["errors"]: return {}
            best = min(run["errors"].keys(), key=lambda k: abs(float(k) - tval))
            return run["errors"][best].get(metric, {})

        eul = np.array([find_err(r, "eulerian").get("max", np.nan) for r in runs])
        lag = np.array([find_err(r, "lagrangian_value").get("max", np.nan) for r in runs])

        rate_e = fit_rate(h_arr, eul)
        rate_l = fit_rate(h_arr, lag)

        kw = dict(color=time_colors[ti], marker="o", markersize=5, linewidth=1.3)
        axes[0].loglog(h_arr, eul, label=f"$t={tval:.1f}$ (r={rate_e:.2f})", **kw)
        axes[1].loglog(h_arr, lag, label=f"$t={tval:.1f}$ (r={rate_l:.2f})", **kw)

    h_ref = np.array([h_arr[0]*1.5, h_arr[-1]*0.8])
    for order, ls in [(1, ":"), (2, "--")]:
        first_errs = runs[0]["errors"]
        if first_errs:
            ref_val = first_errs[list(first_errs.keys())[0]].get("eulerian", {}).get("max", 1e-3)
        else:
            ref_val = 1e-3
        ref = ref_val * (h_ref / h_arr[0])**order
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
    outpath = os.path.join(out_dir, "error_vs_h_multitimes.pdf")
    fig.savefig(outpath, bbox_inches="tight")
    fig.savefig(outpath.replace(".pdf", ".png"), dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {outpath}")



# ═══════════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════════
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path.cwd(),
                        help="directory containing conv_simultaneous")
    parser.add_argument("--output-dir", type=Path, default=Path("manuscript_figures"))
    args = parser.parse_args()

    summary = args.data_dir / SUITE_DIR / SUMMARY_FILE
    with summary.open() as stream:
        runs = sorted((run for run in json.load(stream) if run is not None),
                      key=lambda run: run["nx"])
    for run in runs:
        run["data_dir"] = args.data_dir / run["data_dir"]

    plt.rcParams.update(FIGURE_STYLE)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    make_snapshots(runs, args.output_dir)
    make_gmres_plot(runs, args.output_dir)
    make_error_vs_h(runs, args.output_dir)
    make_error_vs_t(runs, args.output_dir)
    make_error_vs_h_multitimes(runs, args.output_dir)


if __name__ == "__main__":
    main()
