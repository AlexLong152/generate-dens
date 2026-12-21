# Faddeev solver for the three-nucleon bound state (Fortran 90, gfortran, OpenMP, LAPACK).
#   make            optimised build of fad3n
#   make debug      build with run-time checks
#   make clean
#   make OBJ_DIR=build_tnf SUFFIX=_tnf TNF_SRC=/path/to/tnf_mod.f90 fad3n_tnf
#                   fad3n linked with the real three-nucleon force (module tnf_mod, SPEC Sec. 5; it may use
#                   kinds, quadrature, angmom of this folder; further objects in TNF_EXTRA) instead of the dummy
# OBJ_DIR may be left out: it is build$(SUFFIX), so that the two programs never share the objects of a force.  The
# objects are made again when TNF_SRC changes (file tnf_src.txt of OBJ_DIR).

SHELL := /bin/sh
SRC_DIR := src
SUFFIX ?=
OBJ_DIR = build$(SUFFIX)

# settings of this computer (written by ../generateDens.py setup): FC, LAPACK_LIB, BLAS_LIB, MANTLE, ...
-include ../local.env
ifeq ($(origin FC),default)
FC = gfortran
endif
WARN         = -Wall -Wextra -Wno-compare-reals -Wimplicit-interface
opt_FFLAGS   = -O2 -march=native -fopenmp -std=f2018 $(WARN)
debug_FFLAGS = -O0 -g -fopenmp -std=f2018 $(WARN) -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow
FFLAGS ?= $(opt_FFLAGS)
LAPACK_LIB ?= -llapack
BLAS_LIB ?= -lblas
LIBS = $(LAPACK_LIB) $(BLAS_LIB)

TNF_SRC ?= $(SRC_DIR)/tnf_dummy.f90
TNF_EXTRA ?=

LIB_SRCS := kinds.f90 sysutil.f90 lapack_interfaces.f90 quadrature.f90 angmom.f90 interp.f90 channels.f90 potential.f90 perm.f90
LIB_OBJS := $(addprefix $(OBJ_DIR)/,$(LIB_SRCS:.f90=.o))
SOLV_OBJS := $(LIB_OBJS) $(OBJ_DIR)/tnf.o $(OBJ_DIR)/faddeev.o $(OBJ_DIR)/observ.o

all: fad3n$(SUFFIX)

debug:
	$(MAKE) clean
	$(MAKE) FFLAGS="$(debug_FFLAGS)"

fad3n$(SUFFIX): $(SOLV_OBJS) $(OBJ_DIR)/fad3n.o
	$(FC) $(FFLAGS) -o $@ $^ $(TNF_EXTRA) $(LIBS)

$(OBJ_DIR)/tnf.o: $(TNF_SRC) $(OBJ_DIR)/potential.o $(OBJ_DIR)/tnf_src.txt | $(OBJ_DIR)
	$(FC) $(FFLAGS) -J$(OBJ_DIR) -I$(OBJ_DIR) -c $< -o $@

# source of the three-nucleon force of these objects; written only if it differs
$(OBJ_DIR)/tnf_src.txt: FORCE | $(OBJ_DIR)
	@echo '$(TNF_SRC)' | cmp -s - $@ || echo '$(TNF_SRC)' > $@
FORCE:

# the program prints the name of the source of the three-nucleon force (preprocessor symbol TNF_FILE)
$(OBJ_DIR)/fad3n.o: $(SRC_DIR)/fad3n.f90 | $(OBJ_DIR)
	$(FC) $(FFLAGS) -cpp -DTNF_FILE="'$(notdir $(TNF_SRC))'" -J$(OBJ_DIR) -c $< -o $@

$(OBJ_DIR)/%.o: $(SRC_DIR)/%.f90 | $(OBJ_DIR)
	$(FC) $(FFLAGS) -J$(OBJ_DIR) -c $< -o $@

$(OBJ_DIR):
	mkdir -p $(OBJ_DIR)

# module dependencies
$(OBJ_DIR)/lapack_interfaces.o: $(OBJ_DIR)/kinds.o
$(OBJ_DIR)/quadrature.o: $(OBJ_DIR)/kinds.o
$(OBJ_DIR)/angmom.o:     $(OBJ_DIR)/kinds.o
$(OBJ_DIR)/interp.o:     $(OBJ_DIR)/kinds.o
$(OBJ_DIR)/channels.o:   $(OBJ_DIR)/kinds.o $(OBJ_DIR)/angmom.o
$(OBJ_DIR)/potential.o:  $(OBJ_DIR)/kinds.o $(OBJ_DIR)/lapack_interfaces.o $(OBJ_DIR)/quadrature.o $(OBJ_DIR)/channels.o
$(OBJ_DIR)/perm.o:       $(OBJ_DIR)/kinds.o $(OBJ_DIR)/quadrature.o $(OBJ_DIR)/angmom.o $(OBJ_DIR)/interp.o $(OBJ_DIR)/channels.o
$(OBJ_DIR)/faddeev.o:    $(OBJ_DIR)/lapack_interfaces.o $(OBJ_DIR)/channels.o $(OBJ_DIR)/potential.o $(OBJ_DIR)/perm.o $(OBJ_DIR)/tnf.o
$(OBJ_DIR)/observ.o:     $(OBJ_DIR)/channels.o $(OBJ_DIR)/interp.o $(OBJ_DIR)/angmom.o $(OBJ_DIR)/sysutil.o
$(OBJ_DIR)/fad3n.o:      $(SOLV_OBJS)

clean:
	rm -rf $(OBJ_DIR) fad3n$(SUFFIX)

.PHONY: all debug clean FORCE
