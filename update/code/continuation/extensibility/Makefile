# AUTO-07p build and run of the extensibility continuation (replaces the AUTO-97 fcon / f77 Makefile).
# ext.f is legacy Fortran: modern gfortran needs -fallow-argument-mismatch (dop853 is called with scalar
# tolerances), so the executable is built here and the run script then reuses it.
AUTO_DIR ?= $(HOME)/auto-07p
FC     = gfortran
FFLAGS = -g -fopenmp -O -fallow-argument-mismatch -w

run: ext.exe
	AUTO_DIR=$(AUTO_DIR) $(AUTO_DIR)/bin/auto ext.auto

ext.exe: ext.f
	$(FC) $(FFLAGS) -c ext.f -o ext.o
	$(FC) $(FFLAGS) ext.o -o ext.exe $(AUTO_DIR)/lib/*.o

.PHONY: run
