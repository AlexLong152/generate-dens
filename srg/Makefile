# SRG evolution of the NN potential and the transformation back (see README.md)
# settings of this computer (written by ../generateDens.py setup): FC, LAPACK_LIB, BLAS_LIB, MANTLE, ...
-include ../local.env
ifeq ($(origin FC),default)
FC = gfortran
endif
FFLAGS = -O2 -march=native -fopenmp -ffree-line-length-none -Wall
LAPACK_LIB ?= -llapack
BLAS_LIB ?= -lblas
LIBS   = $(LAPACK_LIB) $(BLAS_LIB)
FAD    = ../faddeev/src
B      = build
COMMON = $(B)/kinds.o $(B)/quadrature.o $(B)/srg_flow.o

all: srg_nn srg_deuteron srg_back wf_compare

$(B)/kinds.o: $(FAD)/kinds.f90
	@mkdir -p $(B)
	$(FC) $(FFLAGS) -J $(B) -c $< -o $@
$(B)/quadrature.o: $(FAD)/quadrature.f90 $(B)/kinds.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/srg_flow.o: src/srg_flow.f90 $(B)/kinds.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
srg_nn: src/srg_nn.f90 $(COMMON)
	$(FC) $(FFLAGS) -I $(B) -J $(B) -o $@ $< $(COMMON) $(LIBS)
srg_deuteron: src/srg_deuteron.f90 $(COMMON)
	$(FC) $(FFLAGS) -I $(B) -J $(B) -o $@ $< $(COMMON) $(LIBS)
srg_back: src/srg_back.f90 $(COMMON)
	$(FC) $(FFLAGS) -I $(B) -J $(B) -o $@ $< $(COMMON) $(LIBS)
wf_compare: src/wf_compare.f90 $(B)/kinds.o
	$(FC) $(FFLAGS) -I $(B) -J $(B) -o $@ $< $(B)/kinds.o
clean:
	rm -rf $(B) srg_nn srg_deuteron srg_back wf_compare
.PHONY: all clean
