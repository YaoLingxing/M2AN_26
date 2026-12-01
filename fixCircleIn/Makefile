# run_spacetime_convergence.py invokes this Makefile in a fresh build directory.
.DEFAULT_GOAL := test_spacetime
source_dir := $(dir $(abspath $(lastword $(MAKEFILE_LIST))))
VPATH := $(source_dir)
mg_dir := $(source_dir)advec-diff-mg

ifeq ($(origin FC),default)
FC = gfortran
endif
FFLAGS ?= -O2 -g -fbacktrace
CXXFLAGS ?= -O2 -g
ifeq ($(shell uname -s),Darwin)
LDLIBS ?= -lc++
else
LDLIBS ?= -lstdc++
OPENMP ?= -fopenmp
endif

N ?= 64
objects := parameters.o grid_types.o simulation_utils.o small_solver_mod.o geometry_mod.o \
           advec_diff_solver_mod.o linear_solver_mod.o AdvecDiffMG.o test_spacetime.o

test_spacetime: $(objects)
	$(FC) $(LDFLAGS) -o $@ $(objects) $(LDLIBS) $(OPENMP)

%.o: %.f90
	$(FC) $(FFLAGS) -cpp -ffree-line-length-0 -DCIRCLE_GRID=$(N) -c $< -o $@

AdvecDiffMG.o: $(mg_dir)/AdvecDiffMG.cpp $(mg_dir)/MultiLevelSolver.h $(wildcard $(mg_dir)/include/*)
	$(CXX) $(CXXFLAGS) $(OPENMP) -I$(mg_dir)/include -c $< -o $@

grid_types.o advec_diff_solver_mod.o: parameters.o
simulation_utils.o: parameters.o grid_types.o
geometry_mod.o: parameters.o grid_types.o simulation_utils.o small_solver_mod.o
linear_solver_mod.o: parameters.o grid_types.o simulation_utils.o geometry_mod.o advec_diff_solver_mod.o
test_spacetime.o: parameters.o grid_types.o simulation_utils.o geometry_mod.o linear_solver_mod.o
