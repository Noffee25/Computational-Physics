# Build the lattice Monte Carlo in two flavours:
#   lattice_hq    : class physics routines + xoshiro256** drop-in RANDM (production)
#   lattice_class : class physics routines + the ORIGINAL class RANDM (validation)
# The class routines in class/ are byte-for-byte copies of Materials/fermisubroutines.f
# (split one routine per file by split_class.py so RANDM can be swapped at link time).
FC      = gfortran
# -fwrapv: the class RANDM relies on wrap-around integer overflow (undefined
# behaviour otherwise; with plain -O2 it produces negative numbers -> NaN).
FFLAGS  = -O2 -fwrapv -g -fbacktrace
LEGACY  = -std=legacy
CLASS   = class/fermi_ELOSS.f class/fermi_ENERGY.f class/fermi_XSECT.f class/fermi_EULER.f

CLASSOBJ = $(patsubst class/%.f,build/%.o,$(CLASS))

all: lattice_hq lattice_class

build/%.o: class/%.f | build
	$(FC) $(FFLAGS) $(LEGACY) -c $< -o $@

build/glue.o: src/glue.f | build
	$(FC) $(FFLAGS) $(LEGACY) -c $< -o $@

build/rng_hq.o: src/rng_hq.f90 | build
	$(FC) $(FFLAGS) -J build -c $< -o $@

build/rng_class.o: src/rng_class.f90 | build
	$(FC) $(FFLAGS) -J build -c $< -o $@

WARN    = -Wall -Wno-unused-variable -Wno-unused-dummy-argument

build/mc_modules.o: src/mc_modules.f90 | build
	$(FC) $(FFLAGS) $(WARN) -J build -c $< -o $@

build/lattice.o: src/lattice_main.f90 build/mc_modules.o | build
	$(FC) $(FFLAGS) $(WARN) -J build -c $< -o $@

# unit tests (geometry / estimators), linked against the HQ generator
tests/%: tests/%.f90 build/mc_modules.o build/rng_hq.o build/glue.o $(CLASSOBJ)
	$(FC) $(FFLAGS) -I build $< build/mc_modules.o build/rng_hq.o build/glue.o $(CLASSOBJ) -o build/$(notdir $@)


lattice_hq: build/lattice.o build/mc_modules.o build/rng_hq.o build/glue.o $(CLASSOBJ)
	$(FC) $(FFLAGS) $^ -o $@

lattice_class: build/lattice.o build/mc_modules.o build/rng_class.o build/glue.o $(CLASSOBJ) build/fermi_RANDM.o
	$(FC) $(FFLAGS) $^ -o $@

build:
	mkdir -p build

clean:
	rm -rf build lattice_hq lattice_class

.PHONY: all clean
