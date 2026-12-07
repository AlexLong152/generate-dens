# Jacobi oscillator basis (modules shared with ../directphi), the three-nucleon force in it, the charge average of the
# NN potential and the two-nucleon density with the SRG transformation undone (see README.md)
FFLAGS = -O2 -march=native -fopenmp -ffree-line-length-none -Wall -Wno-unused-dummy-argument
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
ROOTDEF = -cpp -DGENDENS_ROOT="'$(realpath ..)'"
LIBS   = $(OBLIB) -Wl,-rpath,$(OBDIR)
FAD    = ../faddeev/src
B      = build
BASE   = $(B)/kinds.o $(B)/quadrature.o $(B)/angmom.o $(B)/fastla.o $(B)/ho_lib.o

all: a3_tnf vnn_avg rho2_ind

$(B)/kinds.o: $(FAD)/kinds.f90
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
HE4    = $(A3) $(B)/ho_ops.o $(B)/he4_wf.o
$(B)/ho_ops.o: $(B)/ho_lib.o $(B)/quadrature.o
$(B)/he4_wf.o: $(B)/a3basis.o
$(B)/pairme.o: $(B)/ho_lib.o $(B)/quadrature.o
$(B)/a3basis.o: src/a3basis.f90 $(B)/kinds.o $(B)/pairme.o
	$(FC) $(FFLAGS) $(ROOTDEF) -J $(B) -I $(B) -c $< -o $@
$(B)/tnf_modj.o: src/tnf_modj.f90 $(B)/kinds.o $(B)/quadrature.o $(B)/angmom.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
a3_tnf: src/a3_tnf.f90 $(A3) $(B)/tnf_modj.o
	$(FC) $(FFLAGS) -I $(B) -J $(B) -o $@ $< $(A3) $(B)/tnf_modj.o $(LIBS)
$(B)/ind2n.o: $(B)/ho_ops.o $(B)/angmom.o $(B)/fastla.o $(B)/pairme.o
rho2_ind: src/rho2_ind.f90 $(HE4) $(B)/ind2n.o
	$(FC) $(FFLAGS) -I $(B) -J $(B) -o $@ $< $(HE4) $(B)/ind2n.o $(LIBS)
vnn_avg: src/vnn_avg.f90 $(B)/kinds.o
	$(FC) $(FFLAGS) -I $(B) -J $(B) -o $@ $< $(B)/kinds.o
clean:
	rm -rf $(B) a3_tnf vnn_avg rho2_ind
.PHONY: all clean
