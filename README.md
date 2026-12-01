# A Cartesian Grid Method for Advection-Diffusion Equations with Robin Boundary Conditions on Moving Domains

This repository contains the source code for four numerical experiments from the paper.

## One-dimensional simulation

[Code1D](Code1D/) implements the one-dimensional advection-diffusion example with a moving Robin boundary. It compares the numerical solution with a manufactured solution and prints convergence tables for parabolic time-step scaling, spatial refinement, and temporal refinement. Run these commands from the repository root.

```sh
python3 -m pip install numpy scipy pandas
python3 Code1D/main.py
```

## Moving circular interface

[fixCircleIn](fixCircleIn/) solves the manufactured-solution problem inside a moving circular interface. The scripts reproduce the space–time convergence plots, GMRES iteration history, solution snapshots, and membrane overlay. See the [circular interior instructions](fixCircleIn/README.md) for the build and plotting commands.

## Moving star-shaped interface

[fixStarOut](fixStarOut/) solves the manufactured-solution problem outside a moving star-shaped interface. The scripts reproduce the convergence plots, GMRES iteration history, and exterior solution snapshots in `diag_plots/`. See the [star-shaped exterior instructions](fixStarOut/README.md) for the build and plotting commands.

## Coupled chemical simulations

[coupled_chemicals](coupled_chemicals/) contains the two-dimensional experiment from Section 5.3. The Fortran and C++ solver advances the moving interface and solves for chemical concentrations on its interior and exterior. The Python scripts generate the simulation data and plot concentration snapshots, interface profiles, coarse–fine differences, mass conservation diagnostics, and GMRES iteration counts.

See the [coupled simulation instructions](coupled_chemicals/README.md) for software requirements, the full reproduction commands, and a short two-grid example.
