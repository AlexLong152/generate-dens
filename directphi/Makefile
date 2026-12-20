# Direct solution for the amplitude Phi_n (README.md): tables of antisymmetric states, the Hamiltonian h_3 of three
# nucleons, the step between Phi_n and Phi_(n+1), the solver, the densities at momentum transfer q, the three-nucleon
# SRG and the export of the natural states.
# The modules of ../hobasis/src, ../faddeev/src and ../srg/src are compiled from their place and are not changed here.
FFLAGS = -O2 -march=native -fopenmp -std=f2018 -Wall -Wextra -Wno-compare-reals -Wimplicit-interface
# OpenBLAS of the numpy wheel of the interpreter PYTHON (default python3; ../local.env may set it), see ../hobasis/Makefile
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
SRG    = ../srg/src
HOB    = ../hobasis/src
B      = build
BASE   = $(B)/kinds.o $(B)/sysutil.o $(B)/quadrature.o $(B)/angmom.o $(B)/fastla.o $(B)/ho_lib.o $(B)/pairme.o $(B)/a3basis.o \
         $(B)/srg3file.o
# tables and h_3; the step with its transpose (solver); the step of the chain and the densities
TAB    = $(B)/jtower.o $(B)/clusterop.o $(B)/h3mod.o
OWN    = $(TAB) $(B)/phiamp.o $(B)/step3.o
DENS   = $(B)/phiamp.o $(B)/clusterdens.o $(B)/rhoq.o

all: phi3_solve phi3_dens rho3_export rho2_from3 a3_srg_t a3_freqconv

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
$(B)/angmom.o: $(FAD)/angmom.f90 $(B)/kinds.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/srg_flow.o: $(SRG)/srg_flow.f90 $(B)/lapack_interfaces.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/fastla.o: $(HOB)/fastla.f90 $(B)/kinds.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/ho_lib.o: $(HOB)/ho_lib.f90 $(B)/fastla.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/pairme.o: $(HOB)/pairme.f90 $(B)/ho_lib.o $(B)/quadrature.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/a3basis.o: $(HOB)/a3basis.f90 $(B)/pairme.o $(B)/sysutil.o
	$(FC) $(FFLAGS) $(ROOTDEF) -J $(B) -I $(B) -c $< -o $@
$(B)/jtower.o: src/jtower.f90 $(BASE)
	$(FC) $(FFLAGS) $(ROOTDEF) -J $(B) -I $(B) -c $< -o $@
$(B)/clusterop.o: src/clusterop.f90 $(B)/jtower.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/h3mod.o: src/h3mod.f90 $(B)/clusterop.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/phiamp.o: src/phiamp.f90 $(B)/clusterop.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/step3.o: src/step3.f90 $(B)/phiamp.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/clusterdens.o: src/clusterdens.f90 $(B)/phiamp.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/rhoq.o: src/rhoq.f90 $(B)/clusterdens.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/rhoq_stream.o: src/rhoq_stream.f90 $(B)/rhoq.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/srg3file.o: src/srg3file.f90 $(B)/kinds.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/dilation.o: src/dilation.f90 $(B)/a3basis.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/srg_dp.o: src/srg_dp.f90 $(B)/fastla.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@

# solver for Phi_3; densities and Phi_2 from Phi_3
phi3_solve: src/phi3_solve.f90 $(BASE) $(OWN)
	$(FC) $(FFLAGS) -I $(B) -J $(B) -o $@ $< $(BASE) $(OWN) $(LIBS)
phi3_dens: src/phi3_dens.f90 $(BASE) $(OWN) $(DENS) $(B)/rhoq_stream.o
	$(FC) $(FFLAGS) -I $(B) -J $(B) -o $@ $< $(BASE) $(sort $(OWN) $(DENS)) $(B)/rhoq_stream.o $(LIBS)
# natural states with the SRG transformation undone; pair density inside the triples
rho3_export: src/rho3_export.f90 $(BASE) $(B)/dilation.o
	$(FC) $(FFLAGS) $(ROOTDEF) -I $(B) -J $(B) -o $@ $< $(BASE) $(B)/dilation.o $(LIBS)
rho2_from3: src/rho2_from3.f90 $(BASE) $(TAB) $(DENS)
	$(FC) $(FFLAGS) -I $(B) -J $(B) -o $@ $< $(BASE) $(TAB) $(DENS) $(LIBS)
# three-nucleon SRG in the oscillator basis
a3_srg_t: src/a3_srg_t.f90 $(BASE) $(B)/srg_flow.o $(B)/srg_dp.o
	$(FC) $(FFLAGS) $(ROOTDEF) -I $(B) -J $(B) -o $@ $< $(BASE) $(B)/srg_flow.o $(B)/srg_dp.o $(LIBS)
# conversion of a three-nucleon SRG file to another oscillator energy
a3_freqconv: src/a3_freqconv.f90 $(BASE) $(B)/dilation.o
	$(FC) $(FFLAGS) $(ROOTDEF) -I $(B) -J $(B) -o $@ $< $(BASE) $(B)/dilation.o $(LIBS)
clean:
	rm -rf $(B) phi3_solve phi3_dens rho3_export rho2_from3 a3_srg_t a3_freqconv
.PHONY: all clean
