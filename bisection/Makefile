# Antisymmetric states by bisection (README.md).  The programs of this folder are Python; the one Fortran program
# writes the pair force of the other folders as a text file.  Modules of ../hobasis/src and ../faddeev/src are compiled
# from their place and are not changed here.
FFLAGS = -O2 -march=native -fopenmp -std=f2018 -Wall -Wextra -Wno-compare-reals -Wimplicit-interface
-include ../local.env
ifeq ($(origin FC),default)
FC = gfortran
endif
PYTHON ?= python3
OBDIR  ?= $(shell $(PYTHON) -c "import numpy, os; print(os.path.dirname(numpy.__file__) + '.libs')")
OBLIB  ?= $(firstword $(wildcard $(OBDIR)/libscipy_openblas64_*.so))
LIBS   = $(OBLIB) -Wl,-rpath,$(OBDIR)
FAD    = ../faddeev/src
HOB    = ../hobasis/src
B      = build
OBJ    = $(B)/kinds.o $(B)/quadrature.o $(B)/fastla.o $(B)/ho_lib.o $(B)/pairme.o

all: pairdump

$(B)/kinds.o: $(FAD)/kinds.f90
	@mkdir -p $(B)
	$(FC) $(FFLAGS) -J $(B) -c $< -o $@
$(B)/quadrature.o: $(FAD)/quadrature.f90 $(B)/kinds.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/fastla.o: $(HOB)/fastla.f90 $(B)/kinds.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/ho_lib.o: $(HOB)/ho_lib.f90 $(B)/fastla.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/pairme.o: $(HOB)/pairme.f90 $(B)/ho_lib.o $(B)/quadrature.o
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
$(B)/pairdump.o: src/pairdump.f90 $(OBJ)
	$(FC) $(FFLAGS) -J $(B) -I $(B) -c $< -o $@
pairdump: $(B)/pairdump.o $(OBJ)
	$(FC) $(FFLAGS) $^ $(LIBS) -o $@

clean:
	rm -f $(B)/*.o $(B)/*.mod pairdump
