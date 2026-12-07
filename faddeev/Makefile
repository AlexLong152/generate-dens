# Faddeev solver for the three-nucleon bound state (Fortran 90, gfortran, OpenMP, LAPACK).
#   make            optimised build of fad3n and test_perm
#   make debug      build with run-time checks
#   make clean
#   make OBJ_DIR=build_tnf SUFFIX=_tnf TNF_SRC=/path/to/tnf_mod.f90 fad3n_tnf
#                   fad3n linked with the real three-nucleon force (module tnf_mod, SPEC Sec. 5; it may use
#                   kinds, quadrature, angmom of this folder; further objects in TNF_EXTRA) instead of the dummy

SHELL := /bin/sh
SRC_DIR := src
OBJ_DIR := build

# settings of this computer (written by ../generateDens.py setup): FC, LAPACK_LIB, BLAS_LIB, MANTLE, ...
-include ../local.env
ifeq ($(origin FC),default)
FC = gfortran
endif
opt_FFLAGS   = -O2 -march=native -fopenmp -ffree-line-length-none -Wall -Wno-unused-dummy-argument -Wno-unused-variable
debug_FFLAGS = -O0 -g -fopenmp -ffree-line-length-none -Wall -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow
FFLAGS ?= $(opt_FFLAGS)
LAPACK_LIB ?= -llapack
BLAS_LIB ?= -lblas
LIBS = $(LAPACK_LIB) $(BLAS_LIB)

TNF_SRC ?= $(SRC_DIR)/tnf_dummy.f90
TNF_EXTRA ?=
SUFFIX ?=

LIB_SRCS := kinds.f90 quadrature.f90 angmom.f90 interp.f90 channels.f90 potential.f90 perm.f90
LIB_OBJS := $(addprefix $(OBJ_DIR)/,$(LIB_SRCS:.f90=.o))
SOLV_OBJS := $(LIB_OBJS) $(OBJ_DIR)/tnf.o $(OBJ_DIR)/faddeev.o $(OBJ_DIR)/observ.o

all: fad3n$(SUFFIX) test_perm test_coul write_testpot

debug:
	$(MAKE) clean
	$(MAKE) FFLAGS="$(debug_FFLAGS)"

fad3n$(SUFFIX): $(SOLV_OBJS) $(OBJ_DIR)/fad3n.o
	$(FC) $(FFLAGS) -o $@ $^ $(TNF_EXTRA) $(LIBS)

test_perm: $(SOLV_OBJS) $(OBJ_DIR)/test_perm.o
	$(FC) $(FFLAGS) -o $@ $^ $(TNF_EXTRA) $(LIBS)

test_coul: $(LIB_OBJS) $(OBJ_DIR)/test_coul.o
	$(FC) $(FFLAGS) -o $@ $^ $(LIBS)

write_testpot: $(LIB_OBJS) $(OBJ_DIR)/write_testpot.o
	$(FC) $(FFLAGS) -o $@ $^ $(LIBS)

$(OBJ_DIR)/tnf.o: $(TNF_SRC) $(OBJ_DIR)/potential.o | $(OBJ_DIR)
	$(FC) $(FFLAGS) -J$(OBJ_DIR) -I$(OBJ_DIR) -c $< -o $@

$(OBJ_DIR)/%.o: $(SRC_DIR)/%.f90 | $(OBJ_DIR)
	$(FC) $(FFLAGS) -J$(OBJ_DIR) -c $< -o $@

$(OBJ_DIR):
	mkdir -p $(OBJ_DIR)

# module dependencies
$(OBJ_DIR)/quadrature.o: $(OBJ_DIR)/kinds.o
$(OBJ_DIR)/angmom.o:     $(OBJ_DIR)/kinds.o
$(OBJ_DIR)/interp.o:     $(OBJ_DIR)/kinds.o
$(OBJ_DIR)/channels.o:   $(OBJ_DIR)/kinds.o $(OBJ_DIR)/angmom.o
$(OBJ_DIR)/potential.o:  $(OBJ_DIR)/kinds.o $(OBJ_DIR)/quadrature.o $(OBJ_DIR)/channels.o
$(OBJ_DIR)/perm.o:       $(OBJ_DIR)/kinds.o $(OBJ_DIR)/quadrature.o $(OBJ_DIR)/angmom.o $(OBJ_DIR)/interp.o $(OBJ_DIR)/channels.o
$(OBJ_DIR)/faddeev.o:    $(OBJ_DIR)/channels.o $(OBJ_DIR)/potential.o $(OBJ_DIR)/perm.o $(OBJ_DIR)/tnf.o
$(OBJ_DIR)/observ.o:     $(OBJ_DIR)/channels.o $(OBJ_DIR)/interp.o $(OBJ_DIR)/angmom.o
$(OBJ_DIR)/fad3n.o:      $(SOLV_OBJS)
$(OBJ_DIR)/test_perm.o:  $(SOLV_OBJS)
$(OBJ_DIR)/test_coul.o:  $(LIB_OBJS)
$(OBJ_DIR)/write_testpot.o: $(LIB_OBJS)

clean:
	rm -rf $(OBJ_DIR) fad3n$(SUFFIX) test_perm test_coul write_testpot

.PHONY: all debug clean
