# Fortran reader of the potential files (SPEC.md Sec. 3)
# settings of this computer (written by ../generateDens.py setup): FC, LAPACK_LIB, BLAS_LIB, MANTLE, ...
-include ../local.env
ifeq ($(origin FC),default)
FC = gfortran
endif
LAPACK_LIB ?= -llapack
BLAS_LIB ?= -lblas
FFLAGS = -O2 -Wall -fcheck=bounds

read_vnn: read_vnn.f90
	$(FC) $(FFLAGS) -o $@ $< $(LAPACK_LIB) $(BLAS_LIB)

clean:
	rm -f read_vnn
