# run_spacetime_exterior_convergence.py invokes this Makefile in a fresh build directory.
.DEFAULT_GOAL := test_spacetime_exterior
source_dir := $(dir $(abspath $(lastword $(MAKEFILE_LIST))))
VPATH := $(source_dir)
mg_dir := $(source_dir)advec-diff-mg

ifeq ($(origin FC),default)
FC = gfortran
endif
ifeq ($(origin CXX),default)
gcc_major := $(shell $(FC) -dumpversion | cut -d. -f1)
CXX = $(or $(shell command -v g++-$(gcc_major)),g++)
endif
FFLAGS ?= -O3 -march=native -funroll-loops -g -fbacktrace
CXXFLAGS ?= -O3 -march=native -funroll-loops -g
OPENMP ?= -fopenmp
LDLIBS ?= -lstdc++

N ?= 64
objects := parameters.o grid_types.o simulation_utils.o small_solver_mod.o geometry_mod.o \
           advec_diff_solver_mod.o linear_solver_mod.o AdvecDiffMG.o test_spacetime_exterior.o

test_spacetime_exterior: $(objects)
	$(FC) $(LDFLAGS) -o $@ $(objects) $(LDLIBS) $(OPENMP)

%.o: %.f90
	$(FC) $(FFLAGS) $(OPENMP) -cpp -fdefault-real-8 -ffree-line-length-0 -DSTAR_GRID=$(N) -c $< -o $@

AdvecDiffMG.o: $(mg_dir)/AdvecDiffMG.cpp $(mg_dir)/MultiLevelSolver.h $(wildcard $(mg_dir)/include/*)
	$(CXX) $(CXXFLAGS) $(OPENMP) -I$(mg_dir)/include -c $< -o $@

grid_types.o advec_diff_solver_mod.o: parameters.o
simulation_utils.o: parameters.o grid_types.o
geometry_mod.o: parameters.o grid_types.o simulation_utils.o small_solver_mod.o
linear_solver_mod.o: parameters.o grid_types.o simulation_utils.o geometry_mod.o advec_diff_solver_mod.o
test_spacetime_exterior.o: parameters.o grid_types.o simulation_utils.o geometry_mod.o linear_solver_mod.o
