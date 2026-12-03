# Project 5, Part 2: "Unleashing the Claude"

**Why eight and a quarter inches?** This folder holds a Monte Carlo study of fuel-lattice
spacing, from Chicago Pile-1 (uranium lumps in graphite) to a light-water reactor (fuel
rods in water). It is built on the PHYS 250 class subroutines.

The report is **`report/main.pdf`**.

Everything here was written by Claude. The student's own Part 1, `../oppenheimer.f90`,
was read but never modified.

## What the assignment asked, and where it is answered

| Assignment | Answer |
|---|---|
| Reuse the subroutines in the CP-1 geometry (U spheres in a cubic, toroidal lattice) | Model A, report Sec. IV A, Fig. 3 |
| How much closer is the predicted D to the D used in 1942? | Sec. IV A and B, Figs. 3, 4 and 5, Table II |
| Long fuel rods in water: optimal D, and why it differs | Sec. V, Figs. 3(c) and 7 |
| How it compares with real LWR rod spacing | Sec. V B, Table II |

In short: the slab of Part 1 asked for 3.1 times the real CP-1 spacing, and the same
question on the real lattice asks for 1.5 times. Maximizing k∞ instead puts the optimum
within 2% of 8¼ in, still with the class routines; with graphite calibrated to Fermi's
measured k∞ it is 6% below, on a maximum so flat that 8¼ in gives up only 0.5%. For rods
in water k∞ peaks at 1.64 cm. The real 1.26-cm lattice is deliberately under-moderated,
so that losing water lowers the reactivity.

Beyond the assignment, the report also covers:
- full-physics k∞ by power iteration (Model B), with ENDF/B-VIII.0 data processed here;
- a folding error found in the class routine `ELOSS`, which turns every backward scatter
  forward, and its correction;
- CP-1 rebuilt layer by layer: with graphite calibrated only to Fermi's lattice k∞, the
  model follows the one-group reading of his approach-to-critical data to within half a
  percent in k_eff from the 25th layer on, and ends at k_eff = 0.998 at the 57th layer
  (measured: 1.0006). A thermal-flux map and perturbation weights explain the worth of
  the metal lumps and of the original 75-layer plan;
- void and Doppler coefficients, and the JEFF-15 pin-cell benchmark (within 0.25%).

## Layout

| Folder | Contents |
|---|---|
| `code/` | Fortran 2008 transport code (`src/`), the class routines byte-for-byte (`class/`), unit tests (`tests/`), `Makefile`. `make` builds `lattice_hq` (xoshiro256** RNG) and `lattice_class` (original RANDM). |
| `data/` | Nuclear-data processing scripts and the pointwise tables read by Model B. See `data/README.md`. |
| `runs/` | Drivers (`make_*.py`, `runlib.py`) and their outputs (`courseA/`, `keff/`, `pile/`, `migrate/`, `validation/`, `traj/`). |
| `figures/` | One script per figure (`fig_*.py`, shared `style.py`), with the PDF/PNG outputs. |
| `report/` | `main.tex`, `refs.bib`, and `numbers.tex`, which `make_numbers.py` generates from the run outputs. Every simulation number in the text comes from there. |
| `research/` | Sourced facts with page locators and verbatim quotes: CP-1 (Fermi 1952, Reed), LWR specifications and benchmarks, moderator constants. |

## Reproducing

```
cd code && make                         # gfortran; builds lattice_hq, lattice_class
cd ../runs
python3 -I make_courseA.py              # Model A pitch scans
python3 -I make_keff.py  B_uo2 B_metal ...   # Model B studies (see STUDIES in the file)
python3 -I make_pile.py  P_build P_cal P_map ...  # CP-1 layer by layer (see study_jobs)
cd ../figures && for f in fig_*.py; do python3 -I $f; done
cd ../report  && python3 -I make_numbers.py && pdflatex main && bibtex main && pdflatex main && pdflatex main
```

- The run drivers and `make_numbers.py` use only the Python standard library. The figure
  scripts and `data/scripts` need numpy and matplotlib (the Fermi Fig. 6 digitizer also
  needs Pillow), for example in a virtual environment.
- The calibrated-graphite runs depend on a fit. Run `make_keff.py B_cp1_best B_cp1_cal`,
  then `figures/fig_keff_cp1.py`, which writes the calibration to `runs/keff/cp1_cal.json`.
  Then run `make_keff.py B_cp1_calscan` and `make_pile.py P_cal P_cal_early P_plan`.
- `NCPU` sets the number of parallel jobs.
- Model B needs the tables in `data/xs`. To regenerate them, see `data/README.md`
  (about 1 h on 24 cores).
- A Model B lattice point takes about 5 CPU-minutes (2.4 million histories). A pile
  point takes about 12 CPU-minutes.
