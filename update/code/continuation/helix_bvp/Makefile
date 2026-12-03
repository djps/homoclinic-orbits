# Reversible helix homoclinic orbits as an AUTO BVP (todo task 6, check of task 3).  Needs AUTO-07p in $(AUTO_DIR).
AUTO_DIR ?= $(HOME)/auto-07p
FC = gfortran
FFLAGS = -g -fopenmp -O2
FAMILIES ?= 1-pulse\ A 3-pulse 5-pulse 7-pulse

all: check

helix.exe: helix.f90
	$(FC) $(FFLAGS) -c helix.f90 -o helix.o
	$(FC) $(FFLAGS) helix.o -o helix.exe $(AUTO_DIR)/lib/*.o -llapack -lblas

check: helix.exe
	AUTO_DIR=$(AUTO_DIR) python3 helix_check.py

clean:
	rm -f *.o *.mod helix.exe fort.* [bsd].helix seed.dat seed.par run_helix.auto

.PHONY: all check clean
