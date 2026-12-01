# Moving circular interface

This package reproduces the manufactured-solution experiment on the
interior of a moving circular interface from *A Cartesian Grid Method
for Advection-Diffusion Equations with Robin Boundary Conditions on
Moving Domains*.

## Generate the data

The simulation uses GNU Fortran, a C++ compiler, and Make. The driver
and plotters use Python 3.9 or later. Install the plotting dependencies
and run the scripts from this directory.

```sh
python3 -m pip install numpy matplotlib
python3 run_spacetime_convergence.py
python3 plot_manuscript_figures.py
python3 plot_diagnostics.py
```

The run refines space and time together at grid sizes 64, 128, 256, 512,
and 1024. The time step starts at 0.1 and decreases by a factor of four
at each refinement. Each run ends at time 2 and saves fields and
interface coordinates every 0.1 time units. The runner also writes the
bulk and interface concentration errors and the GMRES iteration counts
under `conv_simultaneous/`. The Linux build enables OpenMP for the C++
solver. Set `OMP_NUM_THREADS` to the number of threads you want to use.

`plot_manuscript_figures.py` writes PDF and PNG versions of the solution
snapshots, GMRES iteration history, maximum sampled space–time error versus
grid spacing, error versus time, and error versus grid spacing at selected
times in `manuscript_figures/`. `plot_diagnostics.py` uses the `N=512` run
at times 0.2, 0.8, 1.4, and 2.0. It writes the diagnostic snapshots, membrane
overlay, and a CSV with the rightmost and leftmost interface coordinates in
`diag_plots/`.

For a single-resolution check, run
`python3 run_spacetime_convergence.py --levels 64 --output-dir smoke`.
To plot cached or archived results, pass `--data-dir` to either plotting
script with the path to the directory containing `conv_simultaneous/`.
To write new figures elsewhere, pass `--output-dir`.
