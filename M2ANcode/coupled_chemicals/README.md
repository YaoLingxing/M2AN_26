# Coupled chemistry experiment

This standalone package regenerates the data and five diagnostics
for the moving-interface example in Section 5.3.
The Fortran driver advances the interface and solves the exterior and
interior concentration problems in sequence. The C++ code supplies the
no-flux multigrid solver.

## Generate data and figures

Use GNU Fortran, a C++ compiler, Make, and Python 3.9 or later with NumPy
and Matplotlib. Run these commands from this directory.

```sh
python3 -m pip install numpy matplotlib
python3 run_coupled.py
python3 plot_coupled_diagnostics.py
```

The full run uses (N = 64, 128, 256, 512), stops at `t = 3`, and saves
snapshots every `0.05` time units. Each `Data_Manual_N/` contains the
two bulk fields and masks, interface coordinates, both one-sided traces,
and a `solver.log` with the iteration counts. The full run writes about
490 MiB of snapshot data. The finest grid takes 19,200 time steps.
The plotting script writes PNG and PDF versions of `snapshots`,
`iface_profiles`, `coarse_fine_diff`, `conservation_corrected`, and
`gmres_iters` in `coupled_plots/`.

For a quick end-to-end check with two levels, use a fresh output directory.

```sh
python3 run_coupled.py --levels 64 128 --final-time 0.1 --output-dir smoke
python3 plot_coupled_diagnostics.py --data-dir smoke --output-dir smoke/coupled_plots
```

To redraw the figures from the archived outputs, use the following command.

```sh
python3 plot_coupled_diagnostics.py --data-dir ../../newdual \
    --log ../../newdual/slurm-6849374.out
```

## Diagnostic conventions

The binary fields store the shifted concentration (u=c-1). The plots
recover the physical concentration where needed. As in the archived
figures, snapshots and profiles use `t = 0.5, 1, 2, 3`, and the profile
coordinate is the interface marker parameter on `[0, 2π]`. The corrected
conservation plot integrates the squared mass defect using the elapsed
time between saved samples. The GMRES plot averages the exterior and
interior iteration counts at each step and samples the curves at the
coarsest available level's time points.
