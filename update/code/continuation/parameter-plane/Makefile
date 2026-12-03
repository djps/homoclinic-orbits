# Spectrum curves of the monodromy matrix (redesign of pp.f, which is kept for reference only).
AUTO_DIR ?= $(HOME)/auto-07p
FC     = gfortran
FFLAGS = -g -fopenmp -O2

run: spectrum.exe
	AUTO_DIR=$(AUTO_DIR) $(AUTO_DIR)/bin/auto spectrum.auto

spectrum.exe: spectrum.f90
	$(FC) $(FFLAGS) -c spectrum.f90 -o spectrum.o
	$(FC) $(FFLAGS) spectrum.o -o spectrum.exe $(AUTO_DIR)/lib/*.o -llapack -lblas

clean:
	rm -f *.o *.mod spectrum.exe fort.* b.* s.* d.*

.PHONY: run clean
