# Makefile for the three-nucleon-force module (Fortran 90, gfortran, OpenMP).
#   make            all executables
#   make debug      build with run-time checks
#   make clean      remove objects, modules and executables
# Run with at most 12 threads:  OMP_NUM_THREADS=12 ./bin/<program>

SHELL := /bin/bash
# settings of this computer (written by ../generateDens.py setup): FC, LAPACK_LIB, BLAS_LIB, MANTLE, ...
-include ../local.env
ifeq ($(origin FC),default)
FC = gfortran
endif
opt_FFLAGS   = -O2 -march=native -fopenmp -ffree-line-length-none -Wall -Wno-unused-dummy-argument
debug_FFLAGS = -O0 -g -fopenmp -ffree-line-length-none -Wall -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow
FFLAGS ?= $(opt_FFLAGS)

SRC := src
OBJ := build
BIN := bin

# modules, in the order of their dependencies
MODS := kinds quadrature angmom tnf_mod wavefunction tnf_literal testwf
MODOBJ := $(addprefix $(OBJ)/,$(addsuffix .o,$(MODS)))
PROGS := test_radial test_me test_pw test_mc test_sym test_limits tnf_driver

all: $(addprefix $(BIN)/,$(PROGS))

debug:
	$(MAKE) clean
	$(MAKE) FFLAGS="$(debug_FFLAGS)"

$(BIN)/%: $(OBJ)/%.o $(MODOBJ) | $(BIN)
	$(FC) $(FFLAGS) -o $@ $< $(MODOBJ)

$(OBJ)/%.o: $(SRC)/%.f90 | $(OBJ)
	$(FC) $(FFLAGS) -J$(OBJ) -c $< -o $@

$(OBJ) $(BIN):
	mkdir -p $@

# module dependencies
$(OBJ)/quadrature.o:   $(OBJ)/kinds.o
$(OBJ)/angmom.o:       $(OBJ)/kinds.o
$(OBJ)/tnf_mod.o:      $(OBJ)/kinds.o $(OBJ)/quadrature.o $(OBJ)/angmom.o
$(OBJ)/wavefunction.o: $(OBJ)/kinds.o $(OBJ)/angmom.o
$(OBJ)/tnf_literal.o:  $(OBJ)/kinds.o $(OBJ)/angmom.o
$(OBJ)/testwf.o:       $(OBJ)/kinds.o $(OBJ)/quadrature.o $(OBJ)/angmom.o $(OBJ)/wavefunction.o $(OBJ)/tnf_mod.o
$(addprefix $(OBJ)/,$(addsuffix .o,$(PROGS))): $(MODOBJ)

.SECONDARY:

clean:
	rm -rf $(OBJ) $(BIN)

.PHONY: all debug clean
