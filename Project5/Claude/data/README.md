# Nuclear data for Model B

`xs/` holds the pointwise cross-section tables read by `code/lattice_hq` in the Model B
(`keff`/`migrate`) modes. They were produced here from the ENDF/B-VIII.0 evaluations
(Brown *et al.*, Nucl. Data Sheets 148, 1 (2018); downloaded from the NNDC,
https://www.nndc.bnl.gov/endf-b8.0/) with the Python scripts in `scripts/`. The ENDF files are treated as data: they are parsed, never executed. No
external processing code (NJOY etc.) was built or run.

Carbon is **not** here on purpose: graphite always uses the class routine `XSECT`.

## Pipeline (`scripts/make_xs.py`)

1. **0 K reconstruction** (`reconstruct.py`, `resonance.py`, `endf.py`).
   - MF3 backgrounds are linearised.
   - Resolved resonances (Reich–Moore for U-235/U-238, MLBW/Reich–Moore as given for
     O, Zr) are added on an adaptive grid. Lin–lin interpolation reproduces the
     elastic, capture and fission cross sections to 2×10⁻⁴ relative.
   - The unresolved range uses the infinitely dilute MF3 averages (LSSF = 1). There
     is no probability-table self-shielding.
2. **Doppler broadening.** This is the exact free-gas kernel, SIGMA1 method
   (Cullen & Weisbin, NSE 60, 199 (1976)), in `broaden.py`.
   - It is applied to elastic, capture and fission below 1 MeV, at 293.6 K for H, O
     and Zr, and at 293.6, 600, 900 and 1200 K for U-235/U-238.
   - Above 1 MeV the Doppler width is below 0.1 keV, so the 0 K values are copied.
   - Threshold reactions are not broadened.
3. **Thinning** (`thin.py`) to 10⁻³ relative, keeping all thresholds. Tables span
   10⁻¹¹ to 20 MeV.
4. **Repair of the first production run** (`patch_topend.py`). That run broadened up
   to the top of the table, so within about 6 Doppler widths of the last energy only
   half of the Gaussian kernel was integrated. The worst case was H-1 elastic at
   20 MeV: 0.241 b instead of 0.482 b.
   - Transport never reaches those energies: fission neutrons are capped at 9.999 MeV
     by `ENERGY`, and nothing scatters upward.
   - The tables were repaired in place: for E ≥ 1 MeV the 0 K values are used, and
     every table ends at exactly 20 MeV. Below 1 MeV the partial cross sections are
     unchanged bit for bit.
   - `make_xs.py` itself has since been fixed.

## Files (energies in MeV, cross sections in barns)

| file | content |
|---|---|
| `xs_<NUC>_<T>K.dat` | `E total elastic capture fission other`; capture includes the absorption-type channels (MT 5, 103–117, 600–849); `other` = inelastic (MT 4 = 51–91) + (n,xn) (MT 16, 17, 37, …) |
| `nubar_<NUC>.dat` | `E nubar_total` (MF1/MT452) |
| `inel_<NUC>.dat` | `NLEV n`, `Q q1..qn` (MeV, negative), rows `E s_51 .. s_(50+n) s_cont`; `s_cont` = MT91 + (n,xn), each treated as one evaporated neutron |
| `inel_<NUC>_mt91.dat` | `E theta`, evaporation temperature θ = ⟨E'_cm⟩/2 from MF6/MT91 |
| `xs_summary.json` | number of points and spot values written by `make_xs.py` |

Nuclides: H-1 and O-16 (water and fuel oxygen), natural Zr (Zr-90/91/92/94/96, weighted
51.45/11.22/17.15/17.38/2.80 at.%), U-235 and U-238.

## Validation (`scripts/validate_xs.py` → `validation/`)

`validation/xs_checks.json` and `validation/xs_validation.png` contain:
- grid checks;
- 2200 m/s values;
- resonance integrals;
- the 6.67-eV U-238 resonance at each temperature;
- a comparison of U-235 fission with the course table `u235fission.in`.

The key numbers are listed in the report, Sec. II E.

## Reproduce

```
python -I scripts/make_xs.py   <ENDF dir> xs <cache dir> H1 O16 Zr U238 U235
python -I scripts/validate_xs.py xs ../../u235fission.in validation
```

Runtime is about 1 h on 24 cores, dominated by the U-238 resolved range (2.4 million 0 K
points up to 20 keV).
