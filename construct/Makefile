# construct: constructPhi and constructRho (src/construct.f90) with a command-line driver (src/main.f90).
# The amplitudes, contractions and quadratures are the objects of ../dens (phi_rho.f90 etc.).
# settings of this computer (written by ../generateDens.py setup): FC, LAPACK_LIB, BLAS_LIB, MANTLE, ...
-include ../local.env
ifeq ($(origin FC),default)
FC = gfortran
endif
FFLAGS  = -O2 -march=native -fopenmp -ffree-line-length-none -Wall -Wextra -Wno-compare-reals -Wimplicit-interface
DENS    = ../dens/build
LIB     = $(DENS)/kinds.o $(DENS)/sysutil.o $(DENS)/precision.o $(DENS)/clebsch.o $(DENS)/LebedevLaikov.o $(DENS)/quadrature.o $(DENS)/angmom.o $(DENS)/sphere_quad.o $(DENS)/angmom_mantle.o $(DENS)/phi_rho.o $(DENS)/successor.o
OBJ     = build/construct.o build/main.o
# top folder of the repository: default place of the wave functions, run/output (preprocessor symbol GENDENS_ROOT)
ROOTDEF = -cpp -DGENDENS_ROOT="'$(realpath ..)'"

construct: lib $(OBJ)
	$(FC) $(FFLAGS) -o $@ $(OBJ) $(LIB)

lib:
	$(MAKE) -C ../dens lib

build/%.o: src/%.f90
	@mkdir -p build
	$(FC) $(FFLAGS) -I $(DENS) -J build -c $< -o $@

build/construct.o: src/construct.f90 lib
	@mkdir -p build
	$(FC) $(FFLAGS) $(ROOTDEF) -I $(DENS) -J build -c $< -o $@
build/main.o: build/construct.o

clean:
	rm -rf build construct

.PHONY: lib clean
