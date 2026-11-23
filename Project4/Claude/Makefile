# Project 4 extensions: build and run everything (gfortran >= 9, OpenMP)
#   make          build all programs into bin/
#   make check    validation suite + fast-vs-full kernel check
#   make run      reproduce every data file in data/   (~40 min on 8 cores)

FC     = gfortran
FFLAGS = -O3 -mcpu=native -ffp-contract=off -fwrapv
OMP    = -fopenmp
MOD    = -J bin

PROGS = bin/validate bin/exact_limit bin/mechanism bin/mc_paired bin/naive_single bin/rng_pi

all: $(PROGS)

bin:
	mkdir -p bin data

bin/validate: src/rngs.f90 src/fpemul.f90 src/validate.f90 | bin
	$(FC) $(FFLAGS) $(MOD) $^ -o $@

bin/exact_limit: src/fpemul.f90 src/exact_limit.f90 | bin
	$(FC) $(FFLAGS) $(MOD) $^ -o $@

bin/mechanism: src/mechanism.f90 | bin
	$(FC) $(FFLAGS) $^ -o $@

bin/mc_paired: src/rngs.f90 src/mc_paired.f90 | bin
	$(FC) $(FFLAGS) $(OMP) $(MOD) $^ -o $@

bin/naive_single: src/naive_single.f90 | bin
	$(FC) $(FFLAGS) $^ -o $@

bin/rng_pi: src/rngs.f90 src/rng_pi.f90 | bin
	$(FC) $(FFLAGS) $(OMP) $(MOD) $^ -o $@

check: bin/validate bin/mc_paired
	./bin/validate
	./bin/mc_paired check 100 10000000 20251122

run: all
	./bin/validate      | tee data/validate.log
	./bin/exact_limit   | tee data/exact_limit.log
	./bin/mechanism
	./bin/mc_paired 32 100000 10000000 20261122 | tee data/mc32.log
	./bin/mc_paired 64  20000 10000000 20261123 | tee data/mc64.log
	./bin/naive_single 10000000000
	./bin/rng_pi 2
	./bin/rng_pi 1
	./bin/rng_pi 3
	./bin/rng_pi 4
	./bin/rng_pi 5

clean:
	rm -rf bin/*

.PHONY: all check run clean
