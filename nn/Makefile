# Fortran reader of the potential files (SPEC.md Sec. 3)
FC = gfortran
FFLAGS = -O2 -Wall -fcheck=bounds

read_vnn: read_vnn.f90
	$(FC) $(FFLAGS) -o $@ $< -llapack -lblas

clean:
	rm -f read_vnn
