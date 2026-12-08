# Modules for Phi and the densities from a partial-wave three-nucleon wave function, compiled into ../construct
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
FFLAGS  = -O2 -march=native -fopenmp -ffree-line-length-none -Wall -Wextra -Wno-compare-reals -Wimplicit-interface
XFLAGS  = -O2 -march=native -fopenmp -cpp -w -ffixed-line-length-0
LIB     = build/kinds.o build/sysutil.o build/precision.o build/clebsch.o build/LebedevLaikov.o build/andreasquads.o build/quadrature.o build/angmom.o build/phi_rho.o build/successor.o

lib: $(LIB)

build/%.o: src/%.f90
	@mkdir -p build
	$(FC) $(FFLAGS) -J build -c $< -o $@
# kinds and the system calls are the modules of ../faddeev
build/%.o: ../faddeev/src/%.f90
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

clean:
	rm -rf build

.PHONY: lib clean
