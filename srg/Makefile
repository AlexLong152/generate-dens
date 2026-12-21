# SRG evolution of the NN potential (see README.md)
# settings of this computer (written by ../generateDens.py setup): FC, LAPACK_LIB, BLAS_LIB, MANTLE, ...
-include ../local.env
ifeq ($(origin FC),default)
FC = gfortran
endif
FFLAGS = -O2 -march=native -fopenmp -std=f2018 -Wall -Wextra -Wno-compare-reals -Wimplicit-interface
LAPACK_LIB ?= -llapack
BLAS_LIB ?= -lblas
LIBS   = $(LAPACK_LIB) $(BLAS_LIB)
FAD    = ../faddeev/src
B      = build
COMMON = $(B)/kinds.o $(B)/sysutil.o $(B)/lapack_interfaces.o $(B)/quadrature.o $(B)/srg_flow.o

all: srg_nn

$(B)/kinds.o: $(FAD)/kinds.f90
	@mkdir -p $(B)
	$(FC) $(FFLAGS) -J $(B) -c $< -o $@
$(B)/sysutil.o: $(FAD)/sysutil.f90
	@mkdir -p $(B)
	$(FC) $(FFLAGS) -J $(B) -c $< -o $@
$(B)/lapack_interfaces.o: $(FAD)/lapack_interfaces.f90 $(B)/kinds.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/quadrature.o: $(FAD)/quadrature.f90 $(B)/kinds.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/srg_flow.o: src/srg_flow.f90 $(B)/lapack_interfaces.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
srg_nn: src/srg_nn.f90 $(COMMON)
	$(FC) $(FFLAGS) -I $(B) -J $(B) -o $@ $< $(COMMON) $(LIBS)
clean:
	rm -rf $(B) srg_nn
.PHONY: all clean
