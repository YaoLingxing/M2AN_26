# Invoked by run_coupled.py from a separate build directory for each grid size.
source_dir := $(dir $(abspath $(lastword $(MAKEFILE_LIST))))
VPATH := $(source_dir)
mg_dir := $(source_dir)AdvecDiff2d-noflux
.DEFAULT_GOAL := coupled_chemicals

ifeq ($(origin FC),default)
FC = gfortran
endif
FFLAGS = -O0 -g -fbacktrace -ffpe-trap=invalid,zero,overflow
CXXFLAGS = -O3
ifeq ($(shell uname -s),Darwin)
LDLIBS = -lc++
else
LDLIBS = -lstdc++
endif
N ?= 64

objects := parameters.o grid_types.o simulation_utils.o small_solver_mod.o geometry_mod.o \
           advec_diff_solver_mod.o linear_solver_mod.o AdvecDiffMG.o coupled_chemicals.o

coupled_chemicals: $(objects)
	$(FC) $(LDFLAGS) -o $@ $(objects) $(LDLIBS)

%.o: %.f90
	$(FC) $(FFLAGS) -cpp -fdefault-real-8 -ffree-line-length-0 -DCOUPLED_N=$(N) -c $< -o $@

AdvecDiffMG.o: $(mg_dir)/AdvecDiffMG.cpp $(mg_dir)/MultiLevelSolver.h $(wildcard $(mg_dir)/include/*)
	$(CXX) $(CXXFLAGS) -I$(mg_dir)/include -c $< -o $@

grid_types.o simulation_utils.o advec_diff_solver_mod.o: parameters.o
geometry_mod.o: parameters.o grid_types.o simulation_utils.o small_solver_mod.o
linear_solver_mod.o: parameters.o grid_types.o simulation_utils.o geometry_mod.o advec_diff_solver_mod.o
coupled_chemicals.o: parameters.o grid_types.o geometry_mod.o linear_solver_mod.o simulation_utils.o
