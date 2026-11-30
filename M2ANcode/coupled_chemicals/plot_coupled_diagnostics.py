"""
plot_coupled_diagnostics.py
Plots the five coupled chemistry diagnostics.

Figures produced in coupled_plots/:
  1. snapshots.pdf        -- multi-time concentration field + Gamma(t)
  2. iface_profiles.pdf   -- interface concentration profiles vs arclength
  3. coarse_fine_diff.pdf -- ell-inf coarse-fine difference over time
  4. conservation_corrected.pdf -- C_m^n and E_{m,2}^n vs t
  5. gmres_iters.pdf      -- GMRES iteration counts vs t per level
"""

import argparse
from pathlib import Path
import os
import re
import struct
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

from config import LEVELS, T_FINAL

DATA_DIR = Path.cwd()
OUT_DIR = Path("coupled_plots")
C0         = 1.0          # c = u + C0
DOMAIN_LEN = 2.0          # [-1,1]^2

# ── helpers ──────────────────────────────────────────────────────────────────

def data_dir(nx):
    return DATA_DIR / f"Data_Manual_{nx}"

def read_volume(path):
    """Return nx, ny, u, idf from a manual volume .bin file."""
    with open(path, "rb") as f:
        nx, ny = struct.unpack("ii", f.read(8))
        count  = nx * ny
        u   = np.frombuffer(f.read(8 * count), dtype=np.float64).reshape((ny, nx))
        idf = np.frombuffer(f.read(4 * count), dtype=np.int32 ).reshape((ny, nx))
    return nx, ny, u, idf

def read_iface_coords(path):
    with open(path) as f:
        f.readline()  # marker count
        return np.loadtxt(f)

def read_iface_values(path):
    with open(path, "rb") as f:
        npts = struct.unpack("i", f.read(4))[0]
        return np.frombuffer(f.read(8 * npts), dtype=np.float64)

def available_steps(nx):
    return sorted(int(path.stem.removeprefix("u_in_step"))
                  for path in data_dir(nx).glob("u_in_step*.bin"))

def step_to_time(step, nx):
    return step * LEVELS[nx]

def representative_steps(nx):
    steps = np.array(available_steps(nx))
    times = steps * LEVELS[nx]
    targets = [0.5, 1.0, 2.0, 3.0]
    if times[-1] < targets[0]:
        targets = np.linspace(times[0], times[-1], 4)
    indices = dict.fromkeys(int(np.argmin(np.abs(times - t))) for t in targets)
    return [(steps[i], times[i]) for i in indices]

def time_label(time):
    text = f"{time:g}"
    return f"$t={text if '.' in text else text + '.0'}$"

def cell_size(nx):
    return DOMAIN_LEN / nx

# ── 1. Multi-time snapshots ───────────────────────────────────────────────────

def plot_snapshots():
    """Plot concentration field at t=0.5,1,2,3 for the finest available level."""
    nx = max(nx for nx in LEVELS if available_steps(nx))
    snapshots = representative_steps(nx)

    # global colour limits (merged field c = u + C0) over snap steps
    vmin_g, vmax_g = np.inf, -np.inf
    for s, _ in snapshots:
        dd = data_dir(nx)
        for tag in ("in", "out"):
            path = os.path.join(dd, f"u_{tag}_step{s}.bin")
            if not os.path.exists(path): continue
            _, _, u, idf = read_volume(path)
            idf_val = 1 if tag == "in" else -1
            vals = (u + C0)[idf == idf_val]
            if vals.size:
                vmin_g = min(vmin_g, vals.min())
                vmax_g = max(vmax_g, vals.max())

    fig, axes = plt.subplots(2, 2, figsize=(8, 7.5), constrained_layout=True)
    axes_flat = axes.flatten()
    xe = np.linspace(-1.0, 1.0, nx + 1)
    ye = np.linspace(-1.0, 1.0, nx + 1)

    for ax in axes_flat[len(snapshots):]:
        ax.set_visible(False)

    for ax, (s, t) in zip(axes_flat, snapshots):
        dd     = data_dir(nx)
        merged = np.full((nx, nx), np.nan)

        for tag, idf_val in (("out", -1), ("in", 1)):
            path = os.path.join(dd, f"u_{tag}_step{s}.bin")
            if not os.path.exists(path): continue
            _, _, u, idf = read_volume(path)
            c = u + C0
            mask = (idf == idf_val)
            merged[mask] = c[mask]

        im = ax.pcolormesh(xe, ye, merged,
                           vmin=vmin_g, vmax=vmax_g,
                           cmap="viridis", shading="auto")

        # overlay Gamma(t)
        iface_path = os.path.join(dd, f"interface_step{s}.txt")
        if os.path.exists(iface_path):
            xy = read_iface_coords(iface_path)
            xy_cl = np.vstack([xy, xy[0]])
            ax.plot(xy_cl[:, 0], xy_cl[:, 1], "w-", lw=1.6, alpha=0.9)
            ax.plot(xy_cl[:, 0], xy_cl[:, 1], "k-", lw=0.7, alpha=0.8)

        ax.set_xlabel("$x$")
        ax.set_ylabel("$y$")
        ax.set_aspect("equal")
        ax.plot([], [], ' ', label=time_label(t))
        ax.legend(loc="upper right", fontsize=9, handlelength=0, handletextpad=0)

    cb = fig.colorbar(im, ax=axes_flat[:len(snapshots)].tolist(), shrink=0.85, pad=0.02)
    cb.set_label("$c_h$")

    fig.savefig(os.path.join(OUT_DIR, "snapshots.pdf"), dpi=150)
    fig.savefig(os.path.join(OUT_DIR, "snapshots.png"), dpi=150)
    plt.close(fig)
    print("Saved snapshots.pdf and .png")

# ── 2. Interface concentration profiles ──────────────────────────────────────

def plot_iface_profiles():
    """Plot the one-sided concentrations against the interface parameter s."""
    nx = max(nx for nx in LEVELS if available_steps(nx))
    snapshots = representative_steps(nx)
    colors = plt.cm.plasma(np.linspace(0.15, 0.85, len(snapshots)))
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), constrained_layout=True,
                             sharey=False)

    for (s, t), color in zip(snapshots, colors):
        dd = data_dir(nx)
        iface_path = os.path.join(dd, f"interface_step{s}.txt")
        in_path    = os.path.join(dd, f"u_in_at_interface_step{s}.bin")
        out_path   = os.path.join(dd, f"u_out_at_interface_step{s}.bin")

        if not os.path.exists(iface_path): continue
        xy  = read_iface_coords(iface_path)
        # Use the marker parameter from the archived profiles.
        parameter = np.linspace(0, 2 * np.pi, len(xy) + 1)

        lbl = time_label(t)
        if os.path.exists(in_path):
            u_in = read_iface_values(in_path)
            c_in = u_in + C0
            c_in = np.append(c_in, c_in[0])  # wrap around for exact 2pi closure
            axes[0].plot(parameter, c_in, color=color, label=lbl, lw=1.4)
        if os.path.exists(out_path):
            u_out = read_iface_values(out_path)
            c_out = u_out + C0
            c_out = np.append(c_out, c_out[0])  # wrap around for exact 2pi closure
            axes[1].plot(parameter, c_out, color=color, label=lbl, lw=1.4)

    axes[0].set_xlabel("$s$"); axes[0].set_ylabel(r"$c_{\rm i}|_{\Gamma}$")
    axes[0].legend(fontsize=8, title=r"$c_{\rm i}|_{\Gamma}$")
    axes[1].set_xlabel("$s$"); axes[1].set_ylabel(r"$c_{\rm e}|_{\Gamma}$")
    axes[1].legend(fontsize=8, title=r"$c_{\rm e}|_{\Gamma}$")

    for ax in axes:
        ax.set_xlim(0, 2 * np.pi)
        ax.xaxis.set_major_formatter(ticker.FormatStrFormatter("%.2f"))

    fig.savefig(os.path.join(OUT_DIR, "iface_profiles.pdf"), dpi=150)
    fig.savefig(os.path.join(OUT_DIR, "iface_profiles.png"), dpi=150)
    plt.close(fig)
    print("Saved iface_profiles.pdf and .png")

# ── 3. Coarse-fine difference over time ──────────────────────────────────────

def _mass_field(nx, step, tag):
    dd   = data_dir(nx)
    path = os.path.join(dd, f"u_{tag}_step{step}.bin")
    if not os.path.exists(path):
        return None, None
    _, _, u, idf = read_volume(path)
    return u, idf

def coarse_fine_linf(nx_c, nx_f):
    """
    For each shared save time, compute ell-inf of (c_coarse - c_fine)
    on interior and exterior separately, then return the max over both.
    Coarse field is constant per cell; fine is averaged over 4 subcells.
    """
    steps_c = {round(step_to_time(s, nx_c), 9): s for s in available_steps(nx_c)}
    steps_f = {round(step_to_time(s, nx_f), 9): s for s in available_steps(nx_f)}
    ratio   = nx_f // nx_c

    diffs = []
    times_out = []
    for t in sorted(steps_c.keys() & steps_f.keys()):
        sc, sf = steps_c[t], steps_f[t]

        max_diff = 0.0
        for tag, idf_val in (("in", 1), ("out", -1)):
            uc, idfc = _mass_field(nx_c, sc, tag)
            uf, _ = _mass_field(nx_f, sf, tag)
            if uc is None or uf is None: continue

            cc = uc + C0; cf = uf + C0

            # coarsen fine to coarse grid by averaging ratio×ratio blocks
            # cc shape: (ny_c, nx_c), cf shape: (ny_f, nx_f)
            ny_c_loc = cc.shape[0]; nx_c_loc = cc.shape[1]

            cf_coarsened = cf.reshape(ny_c_loc, ratio, nx_c_loc, ratio).mean(axis=(1, 3))
            idfc_m = (idfc == idf_val)
            if not idfc_m.any(): continue
            diff = np.abs(cc[idfc_m] - cf_coarsened[idfc_m])
            if diff.size:
                max_diff = max(max_diff, diff.max())

        diffs.append(max_diff)
        times_out.append(t)

    return np.array(times_out), np.array(diffs)


def plot_coarse_fine():
    nxs = [nx for nx in LEVELS if available_steps(nx)]
    if len(nxs) < 2:
        print("coarse_fine: need at least 2 levels"); return

    pairs = list(zip(nxs[:-1], nxs[1:]))
    colors = plt.cm.tab10(np.arange(len(pairs)))

    fig, ax = plt.subplots(figsize=(6.5, 4.0), constrained_layout=True)

    for (nx_c, nx_f), col in zip(pairs, colors):
        tv, dv = coarse_fine_linf(nx_c, nx_f)
        N_c = nx_c; N_f = nx_f
        ax.semilogy(tv, dv, color=col,
                    label=f"$N={N_c}\\to{N_f}$", lw=1.5)

    ax.set_xlabel("$t$")
    ax.set_ylabel(r"$\ell^\infty$ diff.")
    ax.legend(fontsize=9)
    ax.set_xlim(0, T_FINAL)

    fig.savefig(os.path.join(OUT_DIR, "coarse_fine_diff.pdf"), dpi=150)
    fig.savefig(os.path.join(OUT_DIR, "coarse_fine_diff.png"), dpi=150)
    plt.close(fig)
    print("Saved coarse_fine_diff.pdf and .png")

# ── 4. Conservation diagnostics ──────────────────────────────────────────────

def compute_conservation(nx):
    """Compute C_m^n and E_{m,2}^n for all saved steps."""
    dd   = data_dir(nx)
    steps = available_steps(nx)
    if not steps: return None, None, None

    h  = cell_size(nx)
    h2 = h * h

    times = []
    Cm    = []

    for s in steps:
        in_path  = os.path.join(dd, f"u_in_step{s}.bin")
        out_path = os.path.join(dd, f"u_out_step{s}.bin")
        if not os.path.exists(in_path) or not os.path.exists(out_path):
            continue

        _, _, u_in,  idf_in  = read_volume(in_path)
        _, _, u_out, idf_out = read_volume(out_path)

        # C_m^n = h² Σ_{interior}(c_i - c0) + h² Σ_{exterior}(c_e - c0)
        #       = h² Σ u_in  + h² Σ u_out   (since u = c - c0)
        sum_in  = u_in [idf_in  == 1 ].sum()
        sum_out = u_out[idf_out == -1].sum()
        Cm.append((sum_in + sum_out) * h2)
        times.append(step_to_time(s, nx))

    times = np.array(times)
    Cm    = np.array(Cm)

    # The fields are saved sparsely, so integrate using their actual time intervals.
    sample_dt = np.diff(times, prepend=0.0)
    Em2 = np.sqrt(np.cumsum(sample_dt * Cm**2))

    return times, Cm, Em2


def plot_conservation():
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.0), constrained_layout=True)
    colors = plt.cm.tab10(np.arange(len(LEVELS)))

    for nx, col in zip(LEVELS, colors):
        if not os.path.isdir(data_dir(nx)) or not available_steps(nx):
            continue
        t, Cm, Em2 = compute_conservation(nx)
        if t is None: continue
        label = f"$N={nx}$"
        axes[0].plot(t, Cm,  color=col, label=label, lw=1.4)
        axes[1].semilogy(t, Em2, color=col, label=label, lw=1.4)

    axes[0].set_xlabel("$t$"); axes[0].set_ylabel("$C_m$")
    axes[0].legend(fontsize=9)
    axes[0].axhline(0, color="k", lw=0.6, ls="--")

    axes[1].set_xlabel("$t$"); axes[1].set_ylabel("$E_{m,2}$")
    axes[1].legend(fontsize=9)

    for ax in axes:
        ax.set_xlim(0, T_FINAL)

    fig.savefig(os.path.join(OUT_DIR, "conservation_corrected.pdf"), dpi=150)
    fig.savefig(os.path.join(OUT_DIR, "conservation_corrected.png"), dpi=150)
    plt.close(fig)
    print("Saved conservation_corrected.pdf and .png")

# ── 5. GMRES iteration counts ────────────────────────────────────────────────

def read_gmres(logs):
    """Return times and mean iteration counts for the two solves per step."""
    step_pattern = re.compile(r"Step\s+\d+\s+Time\s*=\s*([0-9.E+\-]+)")
    gmres_pattern = re.compile(r"(?:GMRES converged.*iterations:|Iterations used:)\s+(\d+)")
    run_pattern = re.compile(r"Running Nx=(\d+)")
    records = {}
    for path in logs:
        nx = time = None
        iterations = []
        with path.open() as stream:
            for line in stream:
                if match := run_pattern.search(line):
                    nx = int(match[1])
                    time = None
                elif match := step_pattern.search(line):
                    time = float(match[1])
                    iterations = []
                elif nx in LEVELS and time is not None and (match := gmres_pattern.search(line)):
                    iterations.append(int(match[1]))
                    if len(iterations) == 2:
                        records.setdefault(nx, []).append((time, np.mean(iterations)))

    return {nx: np.asarray(rows).T for nx, rows in records.items()}


def plot_gmres(logs):
    data = read_gmres(logs)
    if not data:
        print("gmres: no iteration counts found"); return

    colors = plt.cm.tab10(np.arange(len(LEVELS)))
    nxs_sorted = sorted(data.keys())
    ref_times = data[nxs_sorted[0]][0] if nxs_sorted else []

    fig, ax = plt.subplots(figsize=(7, 4.0), constrained_layout=True)

    color_map = dict(zip(LEVELS, colors))

    for nx in nxs_sorted:
        times, iters = data[nx]
        
        # Subsample to points determined by the coarsest grid
        if len(ref_times) > 0:
            sub_times = []
            sub_iters = []
            for rt in ref_times:
                idx = np.argmin(np.abs(times - rt))
                if np.abs(times[idx] - rt) < 1e-4:
                    sub_times.append(times[idx])
                    sub_iters.append(iters[idx])
            times = np.array(sub_times)
            iters = np.array(sub_iters)

        col = color_map.get(nx, "gray")
        # use N_Gamma (npts) in label per instructions
        npts = 5 * nx // 2
        ax.plot(times, iters, color=col, label=f"$N={nx},\\ N_\\Gamma={npts}$",
                lw=1.0, alpha=0.85)

    ax.set_xlabel("$t$")
    ax.set_ylabel("GMRES iters.")
    ax.set_xlim(0, T_FINAL)
    ax.legend(fontsize=9)

    fig.savefig(os.path.join(OUT_DIR, "gmres_iters.pdf"), dpi=150)
    fig.savefig(os.path.join(OUT_DIR, "gmres_iters.png"), dpi=150)
    plt.close(fig)
    print("Saved gmres_iters.pdf and .png")

def main():
    global DATA_DIR, OUT_DIR

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=DATA_DIR,
                        help="directory containing Data_Manual_N folders")
    parser.add_argument("--output-dir", type=Path, default=OUT_DIR)
    parser.add_argument("--log", type=Path, help="combined legacy solver log, such as slurm-6849374.out")
    args = parser.parse_args()

    DATA_DIR, OUT_DIR = args.data_dir, args.output_dir
    if not any(available_steps(nx) for nx in LEVELS):
        parser.error(f"no coupled snapshots found in {DATA_DIR}")
    if args.log and not args.log.is_file():
        parser.error(f"log file does not exist: {args.log}")

    logs = [args.log] if args.log else [
        path for nx in LEVELS if (path := data_dir(nx) / "solver.log").is_file()
    ]
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    plot_snapshots()
    plot_iface_profiles()
    plot_coarse_fine()
    plot_conservation()
    plot_gmres(logs)


if __name__ == "__main__":
    main()
