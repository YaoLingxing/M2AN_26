# Moving star-shaped interface

This package reproduces the manufactured-solution experiment on the
exterior of a moving star-shaped interface from *A Cartesian Grid Method
for Advection-Diffusion Equations with Robin Boundary Conditions on
Moving Domains*.

## Generate the data and figures

Use GNU Fortran, GNU C++ with OpenMP, Make, and Python 3.9 or later with
NumPy and Matplotlib. Run these commands from this directory.

```sh
python3 -m pip install numpy matplotlib
python3 run_spacetime_exterior_convergence.py
python3 plot_diagnostics.py
```

The full run refines space and time together at grid sizes 64, 128, 256,
512, and 1024. The time step starts at 0.1 and decreases by a factor of
four at each refinement. Each run ends at time 2 and saves the exterior
field and interface coordinates every 0.2 time units. The runner also
writes the sampled concentration errors and per-step GMRES iteration
counts under `conv_simultaneous/`. Set `OMP_NUM_THREADS` to the number
of threads you want to use.

The plotter writes four diagnostics in both PDF and PNG to
`diag_plots/`. These show GMRES iterations, maximum sampled space–time
error versus grid spacing, error versus time, and error versus grid
spacing at selected times. It also writes a PNG of the exterior field
and interface at times 0.2, 0.8, 1.4, and 2.0 from the `N=512` run.

For a single-resolution check, use
`python3 run_spacetime_exterior_convergence.py --levels 64 --output-dir smoke`.
To plot archived results, pass `--data-dir` with the path to the
directory containing `conv_simultaneous/`. Use `--output-dir` to select a
different figure directory.
