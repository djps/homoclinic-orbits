# HomCont check of the straight-rod N-pulse curves (todo task 6).  Needs AUTO-07p built in $(AUTO_DIR).
# HomCont's projection routine is patched (homcont_prjctn.patch) in a local copy; AUTO itself is unchanged.
AUTO_DIR ?= $(HOME)/auto-07p
FC = gfortran
FFLAGS = -g -fopenmp -O
CURVES ?= 0:0.02 1:0.06

all: check

build/homcont.o: homcont_prjctn.patch
	mkdir -p build
	cp $(AUTO_DIR)/src/homcont.f90 build/homcont.f90
	cd build && patch homcont.f90 ../homcont_prjctn.patch
	cd build && $(FC) $(FFLAGS) -I $(AUTO_DIR)/src -J . -c homcont.f90 -o homcont.o

rod.exe: rod.f90 build/homcont.o
	$(FC) $(FFLAGS) -c rod.f90 -o rod.o
	$(FC) $(FFLAGS) rod.o -o rod.exe build/homcont.o $$(ls $(AUTO_DIR)/lib/*.o | grep -v '/homcont.o')

check: rod.exe
	AUTO_DIR=$(AUTO_DIR) python3 homcont_check.py $(CURVES)

.PHONY: all check
