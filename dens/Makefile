# he3dens: Phi and densities from a partial-wave three-nucleon wave function
#
# Three routines are taken from the MANTLE code (DensityScattering) and compiled from there, nothing is written there.
# MANTLE = its checkout, by default the folder DensityScattering next to this repository:
#   common-densities/LebedevLaikov.f                 Lebedev-Laikov grids (LebedevLaikovWts)
#   common-densities/andreasquads.f                  Gauss-Legendre points and the radial map (gausleg, TRNS)
#   common-densities/density-modules/clebsch.F       Clebsch-Gordan coefficients (CG)
# The two .f files are compiled with -fdefault-real-8 -fdefault-double-8: most tables of LebedevLaikov.f and pi are
# written without a D exponent and would otherwise be single precision (sum of the weights off by 3e-8).
# settings of this computer (written by ../generateDens.py setup): FC, LAPACK_LIB, BLAS_LIB, MANTLE, ...
-include ../local.env
ifeq ($(origin FC),default)
FC = gfortran
endif
MANTLE ?= ../../DensityScattering
FFLAGS  = -O2 -march=native -fopenmp -ffree-line-length-none -Wall
XFLAGS  = -O2 -march=native -fopenmp -cpp -w -ffixed-line-length-0
LIB     = build/kinds.o build/precision.o build/clebsch.o build/LebedevLaikov.o build/andreasquads.o build/quadrature.o build/angmom.o build/phi_rho.o build/successor.o
OBJ     = $(LIB) build/he3dens.o

he3dens: $(OBJ)
	$(FC) $(FFLAGS) -o $@ $(OBJ)

lib: $(LIB)

build/%.o: src/%.f90
	@mkdir -p build
	$(FC) $(FFLAGS) -J build -c $< -o $@

build/clebsch.o: $(MANTLE)/common-densities/density-modules/clebsch.F build/precision.o
	$(FC) $(XFLAGS) -DVERREV="'MANTLE'" -J build -c $< -o $@

build/LebedevLaikov.o: $(MANTLE)/common-densities/LebedevLaikov.f
	@mkdir -p build
	$(FC) $(XFLAGS) -fdefault-real-8 -fdefault-double-8 -c $< -o $@

build/andreasquads.o: $(MANTLE)/common-densities/andreasquads.f
	@mkdir -p build
	$(FC) $(XFLAGS) -fdefault-real-8 -fdefault-double-8 -c $< -o $@

build/quadrature.o: build/kinds.o
build/angmom.o: build/kinds.o build/clebsch.o
build/phi_rho.o: build/kinds.o build/quadrature.o build/angmom.o
build/successor.o: build/kinds.o build/quadrature.o build/angmom.o build/phi_rho.o
build/he3dens.o: build/kinds.o build/quadrature.o build/angmom.o build/phi_rho.o

# quadrature and Clebsch-Gordan checks (tests/check_extern.f90)
check: $(LIB) tests/check_extern.f90
	$(FC) $(FFLAGS) -I build -J build -o build/check_extern tests/check_extern.f90 $(LIB)
	./build/check_extern

# successor step (inductive route), tests/check_successor.f90
WF ?= ../run/output/sms450_3He_fit_full.wf
JDENS ?= 99
check-successor: $(LIB) tests/check_successor.f90
	$(FC) $(FFLAGS) -I build -J build -o build/check_successor tests/check_successor.f90 $(LIB)
	./build/check_successor $(WF) $(JDENS)

debug: FFLAGS = -O0 -g -fcheck=all -fbacktrace -fopenmp -ffree-line-length-none -Wall -Wextra
debug: clean he3dens

clean:
	rm -rf build he3dens

.PHONY: lib check check-successor debug clean
