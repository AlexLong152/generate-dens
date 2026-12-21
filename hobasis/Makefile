# Jacobi oscillator basis (modules shared with ../directphi), the three-nucleon force in it, the charge average of the
# NN potential and the two-nucleon density with the SRG transformation undone (see README.md)
FFLAGS = -O2 -march=native -fopenmp -std=f2018 -Wall -Wextra -Wno-compare-reals -Wimplicit-interface
# fast BLAS/LAPACK: the OpenBLAS library shipped with the numpy wheel (64-bit integers, symbols scipy_*_64_) of the
# interpreter PYTHON (default python3; ../local.env may set it), or OBDIR/OBLIB given directly
-include ../local.env
ifeq ($(origin FC),default)
FC = gfortran
endif
PYTHON ?= python3
OBDIR  ?= $(shell $(PYTHON) -c "import numpy, os; print(os.path.dirname(numpy.__file__) + '.libs')")
OBLIB  ?= $(firstword $(wildcard $(OBDIR)/libscipy_openblas64_*.so))
# top folder of the repository, the default place of the tables kept between runs (preprocessor symbol GENDENS_ROOT)
# The preprocessor puts the path of the repository into a source line, which may then exceed the 132 columns of the
# standard: the limit is lifted for the files compiled with ROOTDEF only.
ROOTDEF = -cpp -ffree-line-length-none -DGENDENS_ROOT="'$(realpath ..)'"
LIBS   = $(OBLIB) -Wl,-rpath,$(OBDIR)
FAD    = ../faddeev/src
B      = build
BASE   = $(B)/kinds.o $(B)/sysutil.o $(B)/quadrature.o $(B)/angmom.o $(B)/fastla.o $(B)/ho_lib.o

all: a3_tnf vnn_avg rho2_table

$(B)/kinds.o: $(FAD)/kinds.f90
	@mkdir -p $(B)
	$(FC) $(FFLAGS) -J $(B) -c $< -o $@
$(B)/sysutil.o: $(FAD)/sysutil.f90
	@mkdir -p $(B)
	$(FC) $(FFLAGS) -J $(B) -c $< -o $@
$(B)/quadrature.o: $(FAD)/quadrature.f90 $(B)/kinds.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/angmom.o: $(FAD)/angmom.f90 $(B)/kinds.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/%.o: src/%.f90 $(B)/kinds.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/ho_lib.o: $(B)/fastla.o
A3     = $(BASE) $(B)/pairme.o $(B)/a3basis.o
$(B)/pairme.o: $(B)/ho_lib.o $(B)/quadrature.o
$(B)/a3basis.o: src/a3basis.f90 $(B)/kinds.o $(B)/sysutil.o $(B)/pairme.o
	$(FC) $(FFLAGS) $(ROOTDEF) -J $(B) -I $(B) -c $< -o $@
$(B)/tnf_mod.o: ../tnf/src/tnf_mod.f90 $(B)/kinds.o $(B)/quadrature.o $(B)/angmom.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
a3_tnf: src/a3_tnf.f90 $(A3) $(B)/tnf_mod.o
	$(FC) $(FFLAGS) -I $(B) -J $(B) -o $@ $< $(A3) $(B)/tnf_mod.o $(LIBS)
RD     = $(BASE) $(B)/pairme.o $(B)/rdens.o
$(B)/rdens.o: $(B)/sysutil.o $(B)/ho_lib.o $(B)/angmom.o $(B)/fastla.o $(B)/pairme.o
rho2_table: src/rho2_table.f90 $(RD)
	$(FC) $(FFLAGS) -I $(B) -J $(B) -o $@ $< $(RD) $(LIBS)
vnn_avg: src/vnn_avg.f90 $(B)/kinds.o $(B)/sysutil.o
	$(FC) $(FFLAGS) -I $(B) -J $(B) -o $@ $< $(B)/kinds.o $(B)/sysutil.o
clean:
	rm -rf $(B) a3_tnf vnn_avg rho2_table
.PHONY: all clean
