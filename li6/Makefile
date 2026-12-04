# Antisymmetric Jacobi oscillator bases for A nucleons, successor steps, three-nucleon density (see README.md).
# The modules of ../he4/src, ../faddeev/src and ../srg/src are compiled from their place and are not changed here.
FC     = gfortran
FFLAGS = -O2 -march=native -fopenmp -ffree-line-length-none -Wall -Wno-unused-dummy-argument -Wno-unused-variable
# OpenBLAS of the numpy wheel of the interpreter PYTHON (default python3; ../local.env may set it), see ../he4/Makefile
-include ../local.env
PYTHON ?= python3
OBDIR  ?= $(shell $(PYTHON) -c "import numpy, os; print(os.path.dirname(numpy.__file__) + '.libs')")
OBLIB  ?= $(firstword $(wildcard $(OBDIR)/libscipy_openblas64_*.so))
# top folder of the repository, the default place of the tables kept between runs (preprocessor symbol GENDENS_ROOT)
ROOTDEF = -cpp -DGENDENS_ROOT="'$(realpath ..)'"
LIBS   = $(OBLIB) -Wl,-rpath,$(OBDIR)
FAD    = ../faddeev/src
SRG    = ../srg/src
HE4    = ../he4/src
B      = build
BASE   = $(B)/kinds.o $(B)/quadrature.o $(B)/angmom.o $(B)/fastla.o $(B)/ho_lib.o $(B)/pairme.o $(B)/a3basis.o
OWN    = $(B)/jtower.o $(B)/clusterop.o $(B)/sstep.o $(B)/h3mod.o $(B)/rhoq.o

all: a3_srg_t tower_test nucl_rho rho3_export rho2_from3

$(B)/kinds.o: $(FAD)/kinds.f90
	@mkdir -p $(B)
	$(FC) $(FFLAGS) -J $(B) -c $< -o $@
$(B)/quadrature.o: $(FAD)/quadrature.f90 $(B)/kinds.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/angmom.o: $(FAD)/angmom.f90 $(B)/kinds.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/srg_flow.o: $(SRG)/srg_flow.f90 $(B)/kinds.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/fastla.o: $(HE4)/fastla.f90 $(B)/kinds.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/ho_lib.o: $(HE4)/ho_lib.f90 $(B)/fastla.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/pairme.o: $(HE4)/pairme.f90 $(B)/ho_lib.o $(B)/quadrature.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/a3basis.o: $(HE4)/a3basis.f90 $(B)/pairme.o
	$(FC) $(FFLAGS) $(ROOTDEF) -J $(B) -I $(B) -c $< -o $@
$(B)/jtower.o: src/jtower.f90 $(BASE)
	$(FC) $(FFLAGS) $(ROOTDEF) -J $(B) -I $(B) -c $< -o $@
$(B)/%.o: src/%.f90 $(BASE)
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/clusterop.o: $(B)/jtower.o
$(B)/sstep.o: $(B)/clusterop.o
$(B)/h3mod.o: $(B)/clusterop.o
$(B)/rhoq.o: $(B)/sstep.o

$(B)/srg_dp.o: src/srg_dp.f90 $(B)/kinds.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
a3_srg_t: src/a3_srg_t.f90 $(BASE) $(B)/srg_flow.o $(B)/srg_dp.o
	$(FC) $(FFLAGS) $(ROOTDEF) -I $(B) -J $(B) -o $@ $< $(BASE) $(B)/srg_flow.o $(B)/srg_dp.o $(LIBS)
nucl_rho: src/nucl_rho.f90 $(BASE) $(OWN)
	$(FC) $(FFLAGS) $(ROOTDEF) -I $(B) -J $(B) -o $@ $< $(BASE) $(OWN) $(LIBS)
rho3_export: src/rho3_export.f90 $(BASE)
	$(FC) $(FFLAGS) $(ROOTDEF) -I $(B) -J $(B) -o $@ $< $(BASE) $(LIBS)
rho2_from3: src/rho2_from3.f90 $(BASE) $(OWN)
	$(FC) $(FFLAGS) -I $(B) -J $(B) -o $@ $< $(BASE) $(OWN) $(LIBS)
clean:
	rm -rf $(B)
.PHONY: all clean
tower_test: src/tower_test.f90 $(BASE) $(B)/jtower.o
	$(FC) $(FFLAGS) -I $(B) -J $(B) -o $@ $< $(BASE) $(B)/jtower.o $(LIBS)
