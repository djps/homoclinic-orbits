# AUTO-07p (replaces the AUTO-97 fcon / f77 build of the original).
# mag.f is legacy Fortran: modern gfortran needs -fallow-argument-mismatch (dop853 is called with scalar
# tolerances), so the executable is built here and the run script then reuses it.
# Only the first run of auto.mag is defined: c.mag.2-4 never existed, so the script stops after run 1.
AUTO_DIR ?= $(HOME)/auto-07p
FC     = gfortran
FFLAGS = -g -fopenmp -O -fallow-argument-mismatch -w
SCRIPT = auto.mag

run: mag.exe
	AUTO_DIR=$(AUTO_DIR) $(AUTO_DIR)/bin/auto $(SCRIPT)

mag.exe: mag.f
	$(FC) $(FFLAGS) -c mag.f -o mag.o
	$(FC) $(FFLAGS) mag.o -o mag.exe $(AUTO_DIR)/lib/*.o

.PHONY: run
