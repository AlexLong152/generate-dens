# Exchange operator X between the two triples of Phi_3 (A = 6), tests and cost (README.md).
# The modules of ../src, ../../he4/src, ../../faddeev/src are compiled from their place and are not changed.
FC     = gfortran
FFLAGS = -O2 -march=native -fopenmp -ffree-line-length-none -Wall -Wno-unused-dummy-argument -Wno-unused-variable
-include ../../local.env
PYTHON ?= python3
OBDIR  ?= $(shell $(PYTHON) -c "import numpy, os; print(os.path.dirname(numpy.__file__) + '.libs')")
OBLIB  ?= $(firstword $(wildcard $(OBDIR)/libscipy_openblas64_*.so))
# GENDENS_ROOT as in ../Makefile (default places of the tables, overridden by x_test); XDIR = this folder
ROOTDEF = -cpp -DGENDENS_ROOT="'$(realpath ../..)'"
XDEF    = -cpp -DXDIR="'$(realpath .)'"
LIBS   = $(OBLIB) -Wl,-rpath,$(OBDIR)
FAD    = ../../faddeev/src
HE4    = ../../he4/src
LI6    = ../src
B      = build
BASE   = $(B)/kinds.o $(B)/quadrature.o $(B)/angmom.o $(B)/fastla.o $(B)/ho_lib.o $(B)/pairme.o $(B)/a3basis.o
OWN    = $(B)/jtower.o $(B)/clusterop.o $(B)/sstep.o $(B)/xexch.o

all: x_test

$(B)/kinds.o: $(FAD)/kinds.f90
	@mkdir -p $(B)
	$(FC) $(FFLAGS) -J $(B) -c $< -o $@
$(B)/quadrature.o: $(FAD)/quadrature.f90 $(B)/kinds.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/angmom.o: $(FAD)/angmom.f90 $(B)/kinds.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/fastla.o: $(HE4)/fastla.f90 $(B)/kinds.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/ho_lib.o: $(HE4)/ho_lib.f90 $(B)/fastla.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/pairme.o: $(HE4)/pairme.f90 $(B)/ho_lib.o $(B)/quadrature.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/a3basis.o: $(HE4)/a3basis.f90 $(B)/pairme.o
	$(FC) $(FFLAGS) $(ROOTDEF) -J $(B) -I $(B) -c $< -o $@
$(B)/jtower.o: $(LI6)/jtower.f90 $(BASE)
	$(FC) $(FFLAGS) $(ROOTDEF) -J $(B) -I $(B) -c $< -o $@
$(B)/clusterop.o: $(LI6)/clusterop.f90 $(B)/jtower.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/sstep.o: $(LI6)/sstep.f90 $(B)/clusterop.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/xexch.o: src/xexch.f90 $(B)/sstep.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
x_test: src/x_test.f90 $(BASE) $(OWN)
	$(FC) $(FFLAGS) $(XDEF) -I $(B) -J $(B) -o $@ $< $(BASE) $(OWN) $(LIBS)
clean:
	rm -rf $(B) x_test
.PHONY: all clean
