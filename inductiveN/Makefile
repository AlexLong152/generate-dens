# Route through the wave function of all A nucleons: antisymmetric states of 2 .. A nucleons, Hamiltonian, wave
# function, chain Phi_1 -> Phi_2 -> Phi_3 and the densities (README.md).
# The modules of ../directphi/src (tables, h_3, step, densities), ../he4/src and ../faddeev/src are compiled from
# their place and are not changed here.
FFLAGS = -O2 -march=native -fopenmp -ffree-line-length-none -Wall -Wno-unused-dummy-argument -Wno-unused-variable
# OpenBLAS of the numpy wheel of the interpreter PYTHON (default python3; ../local.env may set it), see ../he4/Makefile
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
HE4    = ../he4/src
DIR    = ../directphi/src
B      = build
BASE   = $(B)/kinds.o $(B)/quadrature.o $(B)/angmom.o $(B)/fastla.o $(B)/ho_lib.o $(B)/pairme.o $(B)/a3basis.o
OWN    = $(B)/jtower.o $(B)/clusterop.o $(B)/sstep.o $(B)/h3mod.o $(B)/rhoq.o

all: nucl_rho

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
$(B)/jtower.o: $(DIR)/jtower.f90 $(BASE)
	$(FC) $(FFLAGS) $(ROOTDEF) -J $(B) -I $(B) -c $< -o $@
$(B)/clusterop.o: $(DIR)/clusterop.f90 $(B)/jtower.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/sstep.o: $(DIR)/sstep.f90 $(B)/clusterop.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/h3mod.o: $(DIR)/h3mod.f90 $(B)/clusterop.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/rhoq.o: $(DIR)/rhoq.f90 $(B)/sstep.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
nucl_rho: src/nucl_rho.f90 $(BASE) $(OWN)
	$(FC) $(FFLAGS) $(ROOTDEF) -I $(B) -J $(B) -o $@ $< $(BASE) $(OWN) $(LIBS)
clean:
	rm -rf $(B)
.PHONY: all clean
