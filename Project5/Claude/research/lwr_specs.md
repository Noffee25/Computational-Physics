# LWR lattice data, pin-cell benchmarks and under-moderation: sources for the HW5 extension

These are research notes for the LWR half of the extension: a long fuel rod in water versus the CP-1 graphite lattice. The machine-readable version is `lwr_specs.json` in this folder. It holds 90 facts, each with a source, locator, short verbatim quote and confidence.

- **Verification.** Every quoted number was checked against the downloaded text of the source; page numbers are the printed ones.
- **Derived numbers** (number densities, Vm/Vf, H/U, outlet temperature, implied boron ppm) come from `Claude/data/scripts/lwr_derived.py`, which does arithmetic only on the cited inputs. To rerun it: `python -I lwr_derived.py > derived.json`.
- **Confidence flags.** "High" means read in the primary document. "Medium" means a secondary transcription or my own derivation. "Low" means the document could not be read (see Section 7).

---

## 0. Quick reference: what to put in the model

**LWR rod in water.** Westinghouse 17x17 rod with 0.374-in OD (VERA / Watts Bar 1):

| Quantity | Value | Source |
|---|---|---|
| Fuel pellet radius | 0.4096 cm | VERA Rev. 4, Table 1, p. 4 |
| Clad inner / outer radius | 0.418 / 0.475 cm (Zircaloy-4, 6.56 g/cc) | VERA Rev. 4, Table 1, p. 4; Sec. 2, p. 18 |
| Gap | He, 0.0084 cm radial | VERA Rev. 4, Table 1 |
| Rod pitch (square) | 1.26 cm | VERA Rev. 4, Table 1 |
| Active (fuel-stack) length | 365.76 cm (12 ft); AP1000: 4.26 m | VERA Rev. 4, Table 1; HSE 2008, p. 9 |
| UO2 density | 94.5 % of 10.96 g/cc = 10.36 g/cc; 10.257 g/cc "effective" (dish/chamfer smeared) | VERA Rev. 4, Sec. 2.2, p. 18 |
| Enrichment | 2.11 / 2.619 / 3.10 wt% (WBN1 cycle 1); AP1000 2.35-4.95 % | VERA Rev. 4, Sec. 2.1; HSE 2008, p. 9 |
| Vm/Vf (pin cell) | 1.667 (1.950 assembly-averaged) | derived |
| H/U atom ratio | 4.86 cold (20 °C); 3.62 at HZP (565 K, 2250 psia) | derived |
| Water, 20 °C | 0.998207 g/cc; N(H2O) = 0.033368, N(H) = 0.066736 /(b·cm) | NIST WebBook (IAPWS-95) |
| Water, HZP 565 K, 15.513 MPa | 0.742719 g/cc; N(H2O) = 0.024828, N(H) = 0.049655 /(b·cm) | NIST WebBook (IAPWS-95) |

**Benchmark for comparison.** The closest published benchmark to a cold, unborated simplified Monte Carlo (MC) is **JEFF Report 15, UOX pin cell, Case 1**. Its continuous-energy MC k∞ is:
- 1.3891-1.3901 for the square cell (reflective; five MC results). MCNP-4B (Cadarache) gives 1.38979 ± 0.00007.
- 1.3873-1.3881 for the equivalent cylinder.

See Section 3.1.

---

## 1. Westinghouse 17x17 PWR

### 1.1 Rod and lattice geometry

Two fully public, documented 17x17 geometries exist. They differ in rod diameter.

| Parameter | BEAVRS rev. 2.0.2 (0.360-in rod) | VERA / Watts Bar 1 (0.374-in rod) | ORNL W 17x17 STD | AP1000 DCD Table 4.1-1 (**not verified**) |
|---|---|---|---|---|
| Pellet radius (diameter) | 0.39218 cm (0.3088 in) | 0.4096 cm (0.3225 in) | 0.410 cm | (0.3225 in) |
| Clad inner radius | 0.40005 cm | 0.418 cm | 0.418 cm | - |
| Clad outer radius (OD) | 0.45720 cm (0.360 in) | 0.475 cm (0.374 in) | 0.475 cm | (0.374 in) |
| Clad thickness | 0.0225 in (0.05715 cm) | 0.057 cm | 0.057 cm | (0.0225 in) |
| Pellet-clad gap (radial) | 0.00787 cm, He | 0.0084 cm, He | 0.008 cm | - |
| Rod pitch | 1.25984 cm (0.496 in) | 1.26 cm | 1.260 cm | (0.496 in) |
| Assembly pitch | 21.50364 cm (8.466 in) | 21.50 cm (0.04 cm half-gap) | - | - |
| Active length | 365.76 cm (144 in) | 365.76 cm (rod 385.1 cm) | 365.76 cm | 4.26 m (HSE); (168 in) |
| Rods / guide tubes / instr. tube | 264 / 24 / 1 | 264 / 24 / 1 | 264 / 25 thimbles total | 264 / 24 / 1 (ONR) |
| Guide tube radii | - | 0.561 / 0.602 cm (IT 0.559 / 0.605) | 0.572 / 0.612 cm | - |

Locators:
- **BEAVRS:** Fig. 2 (p. 5), Table 1 (p. 3), Table 2 (p. 13), Sources 5, 8-10, 30-31 (pp. 80-107).
- **VERA Rev. 4:** Table 1 (p. 4), Table 2 (p. 5), Table 4 (p. 7). VERA states: "All input is provided at cold conditions."
- **ORNL/TM-2021/2330:** Sec. 2.3.1, p. 4. The table is captioned "Table 2" in the body but listed as Table 1 in the List of Tables.
- **ONR-GDA-AR-11-005:** para 30.

Note: 0.360 in is the rod size of the Westinghouse OFA/Vantage-5 family. That is general knowledge; BEAVRS does not name the fuel type.

### 1.2 Materials

**UO2 density:**
- **BEAVRS** (Tables 4-8, pp. 43-45): 10.31341 (1.6 %), 10.29748 (2.4 %), 10.30166 (3.1 %), 10.34115 (3.2 %) and 10.35917 g/cc (3.4 %). These are about 94.0-94.5 % of 10.96 g/cc and were inferred from utility heavy-metal loadings (Source 49).
- **VERA:** 94.5 % TD. Quote: "The fuel pellet density is listed in Reference 1 as 94.5% of theoretical (10.96 g/cc), which is 10.36 g/cc."
- **ORNL** (5 wt% model): 10.41 g/cc = 95 % TD.
- **AP1000 DCD:** about 95.5 % TD, seen only in a search snippet (low confidence).

**Enrichment:**
- **BEAVRS:** cycle 1 at 1.60 / 2.40 / 3.10 wt%; cycle-2 feed at 3.20 / 3.40 wt% (Table 1).
- **VERA WBN1 cycle 1:** 2.11 / 2.619 / 3.10 wt%, with U-234 = 0.007731·w^1.0837 and U-236 = 0.0046·w (Table 17).
- **AP1000:** 2.35-4.95 % (HSE 2008, p. 9).

**Cladding:**
- **Zircaloy-4.** BEAVRS gives 6.55 g/cc, by weight O 0.00125, Fe 0.0021, Cr 0.0010, Sn 0.0145, Zr balance (Source 61, p. 143). VERA gives 6.56 g/cc.
- **AP1000:** "contained in ZIRLO™ (Ref. 8) tubing" (ONR para 34).
- **Nominal alloy compositions** (Motta et al. 2015, Table 1, p. 314; wt%):

| Alloy | Sn | Nb | Fe | Cr | O |
|---|---|---|---|---|---|
| Zircaloy-4 | 1.3 | - | 0.2 | 0.1 | - |
| ZIRLO | 1.0 | 1.0 | 0.1 | - | - |
| Optimized ZIRLO | 0.67 | 1.0 | 0.1 | - | - |
| M5 | - | 1.0 | - | - | 0.14 |
| E110 (VVER) | - | 1.0 | - | - | - |

Motta et al. (p. 315): "Throughout the 1990s and 2000s, ZIRLO and M5 became the dominant alloys for the replacement of Zircaloy-4 in PWRs."

### 1.3 Coolant conditions (4-loop Westinghouse; BEAVRS and Watts Bar are both 3411 MWth)

| Quantity | Value | Source |
|---|---|---|
| System pressure | 2250 psia = 15.513 MPa | BEAVRS Table 1; VERA Table 18 |
| Inlet temperature | 565 K (557.7 °F); BEAVRS HZP tests at 560 °F | VERA Table 18 (p. 19); BEAVRS Table 21 (p. 63) |
| Core-average temperature at HFP | 585 K (592.8 °F) | VERA Table 18 |
| Outlet temperature | about 324.5 °C (597.7 K, 616 °F) vessel mixed-mean; about 327.4 °C (600.5 K) core exit with 9 % bypass | **derived** energy balance (3411 MW, 144.7 Mlb/h, NIST enthalpies), medium confidence |
| Flow | 144.7 Mlb/h, 9 % bypass (VERA); 61.5×10⁶ kg/h, 5 % bypass assumed (BEAVRS) | VERA Table 18; BEAVRS Table 1 |
| Moderator density | 0.743 g/cc at HZP (565 K); 0.661 g/cc at 600 K; HFP average 0.700 g/cc (585 K) | VERA Sec. 2, P1-1; NIST |
| AP1000 (unverified DCD) | 3400 MWt, Tin about 535 °F, Tout about 610 °F, 2250 psia | DCD Rev. 19 Table 4.1-1 (ML11171A443), not readable |

### 1.4 Soluble boron range

- **BEAVRS (measured):**
  - HZP all-rods-out critical boron: 975 ppm in cycle 1 (isothermal temperature coefficient, ITC, −1.75 pcm/°F) and 1405 ppm in cycle 2 (ITC −1.71 pcm/°F) (Tables 22-23, pp. 65-66).
  - HFP letdown: 599 ppm at 4 EFPD falling to 0 at 326 EFPD (cycle 1), and 918 ppm at 13 EFPD falling to 104 at 257 EFPD (cycle 2) (Table 24, p. 70).
- **VERA / WBN1:** HZP BOC ARO critical boron is 1291 ppm (Table 18). VERA Problems 1 and 2 use 1300 ppm.
- **AP1000:**
  - The design uses extensive fixed burnable absorbers. ONR para 84: "The design proposed has an initial boric acid concentration below 1000ppm."
  - Gray rods handle load follow. ONR para 47: "This minimises the need for changes to the concentration of soluble boron."
  - The computed first-core HZP startup critical boron is 1313 ± 0.1 ppm with Monte Carlo and 1310 ppm with VERA-CS (Franceschini et al. 2014, Table 1).
  - My reading is that ONR's "<1000 ppm" refers to a different state (for example equilibrium xenon at power) than the zero-xenon HZP startup value. This is not stated in either source.
- **Typical range:** about 0-1400 ppm over a cycle. The highest values occur at HZP BOC.

---

## 2. Other lattices (brief)

| Lattice | Pitch | Rod OD | Pellet | Notes | Source |
|---|---|---|---|---|---|
| GE14-like 10x10 BWR | 1.3 cm | 1.03 cm (r 0.515) | r 0.438 cm | clad IR 0.447; two oversized water rods; channel 0.1651 cm; assembly pitch 15.24 cm; HFP 600 K moderator, 900 K fuel, 1,040 psia; voids 0/40/80 % | VERA BWR (Lawing et al. 2022), Table I |
| GE-9 8x8 BWR | 1.6256 cm | 1.2268 cm | r 0.53213 cm | one large water rod r 1.600/1.620 cm | same |
| Peach Bottom type 6 8x8 | 1.6256 cm | 1.2268 cm | r 0.5207 cm | channel 0.254 cm | same |
| ATRIUM 10 (10x10, 91 rods) | 1.295 cm | 1.006 cm (r 0.503) | r 0.433 cm | clad IR 0.442; 3x3 central water channel (3.355 cm inner, 0.072 cm wall); fuel channel 13.406 cm inner, 0.254 cm; 10.55 g/cc (96 % TD); Zircaloy-2 | ORNL/TM-2021/2330, Sec. 2.3.2 |
| PB-2 BWR (7x7) unit cell | 1.875 cm | 1.43002 cm | D 1.21158 cm | 2.93 w/o, 10.42 g/cc; HZP 552.833 K, 753.978 kg/m³; HFP 40 % void, 460.72 kg/m³ | UAM Vol. I, Fig. 3 |
| VVER-1000 (Kozloduy-6) | 1.275 cm, triangular | 0.91 cm | D 0.756 cm, 0.14 cm hole | 3.3 w/o, 10.4 g/cc; Zr+1 %Nb; 312 rods, 18 GT, 1 water tube per hexagonal assembly; HZP 552.15 K, 767 kg/m³ | UAM Vol. I, Figs. 5, 10 |
| B&W 15x15 (TMI-1) | 1.4427 cm | 1.0928 cm | D 0.9391 cm | 4.85 w/o, 10.283 g/cc; 208 rods / 16 GT / 1 IT; HZP 551 K, 766 kg/m³ | UAM Vol. I, Figs. 4, 9 |
| CANDU 6 | 28.575 cm square (channels) | 37-element natural-UO2 bundles, 49.53 cm long, 12 per channel | - | D2O moderator ≥ 99.75 wt%; D2O coolant; Zr-2.5 %Nb pressure tubes; fresh-lattice k∞ about 1.08 ("~ 80 milli-k supercritical") | Rouben, AECL, pp. 1-3, 22 |

Moderator-to-fuel ratios (derived, in-channel cell water only) are 1.42 for the GE14-like cell and 1.50 for ATRIUM-10. BWRs add more water in the water rods and bypass, then lose it to voids.

---

## 3. Pin-cell k-inf benchmarks

### 3.1 Primary recommendation: JEFF Report 15, PWR UOX pin cell (cold, unborated)

Citation: Rowlands et al., *LWR Pin Cell Benchmark Intercomparisons*, JEFF Report 15, OECD/NEA, 1999.

**Specification (Appendix 1, p. 37):**
- **Geometry:** a three-region cylinder. Quote: "The outer radii of the three regions are 0.4 cm, 0.45 cm and 0.6770275 cm. This outer radius corresponds to a square cell with L/2 = 0.6 cm." There is no gap.
- **Fuel:** UO2 with U-235 7.0803e-4, U-238 2.2604e-2 and O-16 4.6624e-2 atoms/(b·cm). This is 3.0 wt% and 10.45 g/cc (derived).
- **Clad:** Zr at 4.3241e-2.
- **Water:** H 6.6988e-2 and O 3.3414e-2 as printed, with "Alternatively H2O 0.033494" (1.002 g/cc). H/2 = 0.033494, so the printed O value looks like a digit slip.
- **Cases:**
  - Case 1: everything at 293 K.
  - Case 2: as Case 1 but with 0.7 × water density.
  - Case 3: 0.7 × water density with fuel / clad / coolant at 900 / 600 / 550 K.
  - Case 4: 0.7 × water density, everything at 550 K.
- **Leakage:** zero. **Boron:** none. Vm/Vf = 1.599; H/U = 4.60 (derived).

**Results (JEF-2.2 data):**

| Code (lab) | Case 1, cylinder (Table 1(a), p. 15) | Case 1, square cell (Table 1(b), p. 16) |
|---|---|---|
| MCNP-4A (Petten) | 1.38774 ± 0.00040 | 1.39011 ± 0.00040 |
| MCNP-4B (Cadarache) | 1.38731 ± 0.00007 | 1.38979 ± 0.00007 |
| TRIPOLI-4 (Saclay) | 1.38805 ± 0.00046 | 1.38997 ± 0.00027 |
| MCNP-4A (Stuttgart) | - | 1.38994 ± 0.00060 |
| MONK-7 | - | 1.38910 ± 0.00010 |

- **Cases 2-4, cylinder (MCNP-4A Petten):** 1.33452, 1.30309 and 1.31492.
- **Square cell versus cylinder:** the square reflected cell is higher than the cylinder with a white boundary by +237 ± 56 (MCNP-4A), +248 ± 10 (MCNP-4B) and +192 ± 53 (TRIPOLI) × 10⁻⁵ (p. 16). The report attributes this mainly to about 1.4 % less U-238 resonance capture in the square cell (p. 9). If the model uses a cylindrical (Wigner-Seitz) cell, compare it against the cylinder column.
- **Moderator removal (Table 2, p. 17):** cutting the water density by 30 % lowers k∞ by 0.05322 ± 0.00060 (MCNP) and 0.05220 ± 0.00100 (TRIPOLI-4). This directly shows that the standard lattice is under-moderated.
- **Introduction (p. 7):** "A feature of the pin cells is the large value of k∞, about 1.4 for the UOX pin cell (at room temperature)".

Why this one: it is cold, has no boron, gives a complete geometry and composition, and has several independent continuous-energy MC solutions. It is the right comparison for a simplified MC built on the HW5 Fermi-style routines. The JEF-2.2 data vintage changes k by at most a few hundred pcm, which is far below the accuracy of a simplified model.

### 3.2 VERA Problem 1 (HZP, 1300 ppm, reflective single pin)

Citation: Godfrey, CASL-U-2012-0131-004 Rev. 4, 2014.

**Specification (Tables P1-1 to P1-4, pp. 20-23):**
- Geometry from Section 1.1; UO2 at 10.257 g/cc, 3.1 %; 1300 ppm boron; 2250 psia.
- "Reflective boundary conditions are applied on all sides."
- Fuel number densities: U-234 6.11864e-6, U-235 7.18132e-4, U-236 3.29861e-6, U-238 2.21546e-2, O 4.57642e-2.
- Moderator 1A: H 4.96224e-2, O 2.48112e-2, B-10 1.07070e-5, B-11 4.30971e-5. These imply 1300 ppm (derived check).

| Case | Moderator T | Fuel T | Moderator density | k∞, KENO-VI CE ENDF/B-VII.0 (Table P1-5, p. 23) |
|---|---|---|---|---|
| 1A | 565 K | 565 K | 0.743 g/cc | 1.187038 ± 0.000054 |
| 1B | 600 K | 600 K | 0.661 g/cc | 1.182149 ± 0.000068 |
| 1C | 600 K | 900 K | 0.661 g/cc | 1.171722 ± 0.000072 |
| 1D | 600 K | 1200 K | 0.661 g/cc | 1.162603 ± 0.000071 |
| 1E (IFBA) | 600 K | 600 K | 0.743 g/cc | 0.771691 ± 0.000076 |

- **Rev. 2** (CASL-U-2013-0281-000, OSTI 3015560) gives 1A = 1.187820 ± 0.000071 (Table P1-5, p. 21). Its ENDF/B-VI.8 value is 1.183262 ± 0.000106 (App. A, p. 78). Cite the value together with its revision.
- **Problem 2A** (2D assembly, no poisons, 565 K) = 1.182175 ± 0.000017 (Table P2-5, p. 30).

### 3.3 Mosteller Doppler-defect benchmark (HZP 600 K, 1400 ppm)

Citation: Mosteller, LA-UR-07-0922, M&C+SNA 2007, OSTI 986512.

**Conditions (pp. 1-2):** "At HZP everything - fuel, cladding, and borated moderator - is at a uniform 600 K. At HFP, the fuel is at 900 K, while everything else still is at 600 K. The soluble boron concentration in the moderator is 1400 ppm for all cases." The calculations used MCNP5 with 550 generations of 10,000 neutrons, 50 skipped.

| Enrichment (wt%) | HZP k∞ (ENDF/B-VII.0) | HFP k∞ | Doppler coefficient (pcm/K) |
|---|---|---|---|
| 0.711 | 0.66661 ± 0.00019 | 0.66108 | −4.18 |
| 1.6 | 0.96176 ± 0.00027 | 0.95411 | |
| 2.4 | 1.09955 ± 0.00027 | 1.09077 | |
| 3.1 | 1.17741 ± 0.00029 | 1.16794 ± 0.00028 | −2.30 ± 0.10 |
| 3.9 | 1.24054 ± 0.00032 | 1.23048 | |
| 4.5 | 1.27621 ± 0.00028 | 1.26598 | |
| 5.0 | 1.30027 ± 0.00029 | 1.28959 | −2.12 |

(Table II, p. 3; ENDF/B-V gives 1.17563 at 3.1 % HZP.)

- **Geometry (medium confidence),** transcribed in the mit-crpg OpenMC model (`doppler-defect/make_inputs.py`):
  - At 600 K: fuel radius 0.39398, clad 0.40226 / 0.45972, pitch 1.26678 cm.
  - At 300 K: 0.39306, 0.40077 / 0.45802, 1.26209 cm.
- The original specification (LA-UR-06-2968) was not obtained.
- The enrichment sweep is useful for checking the k∞-versus-enrichment trend of a model.

### 3.4 OECD/NEA UAM Phase I pin cells (unborated, multi-code means)

**Specification** (NEA/NSC/DOC(2013)7):
- TMI-1 PWR: Fig. 4, p. 33.
- PB-2 BWR: Fig. 3, p. 32.
- Kozloduy-6 VVER: Fig. 5, p. 33.
- KRITZ-2: Tables 10-12, p. 35. Quote (p. 34): "For this exercise, the pin-cell should be modelled with no boron present."
- Boundary conditions: the square cell is reflective on all faces; the cylindrical cell is white at the outer boundary.

**Results** (NEA/NSC/R(2021)5, Table B.1, p. 91, mean of all submissions):

| Cell | HZP / cold | HFP / hot |
|---|---|---|
| TMI-1 PWR (4.85 w/o, Vm/Vf 1.65) | 1.430 (23 sets of results, nominal range ~1 200 pcm) | 1.413 |
| PB-2 BWR (2.93 w/o) | 1.345 | 1.232 (40 % void) |
| VVER-1000 (3.3 w/o) | 1.349 | 1.332 |
| KRITZ-2:1 (1.86 w/o, pitch 1.485 cm, Vm/Vf 1.17) | 1.239 (cold 19.7 °C) | 1.193 (248.5 °C) |
| KRITZ-2:13 (pitch 1.635 cm, Vm/Vf 1.70) | 1.270 (cold 22.1 °C) | 1.242 (243.0 °C) |

The two KRITZ-2 cells differ only in pitch, so they isolate the effect of moderation (Sec. 4.1, p. 71): "The KRITZ-2:13 experiment has a larger pitch than KRITZ-2:1 and thus more moderation. This leads to larger predicted k-inf mean values".

### 3.5 Six-factor reference (useful for checking the HW5 factor estimates)

Source: MIT-NFC-PR-082 (Kazimi, Hejzlar et al. 2006), Table 9.3, p. 137. Case: fresh 4.95 w/o Westinghouse 17x17 solid pin, MCNP-4C, poison-free, hot (fuel 600/900 K, moderator 583.1/600 K).

| Factor | Value |
|---|---|
| ε | 1.410 |
| η | 1.910 |
| f | 0.9576 |
| p | 0.5417 |
| k∞ | 1.397 |
| Fuel temperature coefficient (FTC) | −3.60 pcm/K |
| Moderator temperature coefficient (MTC) | −86.3 pcm/K |

ε is defined with a 0.5 eV thermal cutoff, and both coefficients are defined as Δk/ΔT.

---

## 4. Water number densities (NIST WebBook, IAPWS-95)

Method: N(H2O) = ρ·N_A/M, with M = 18.01528 g/mol and N_A = 6.02214076e23 /mol; N(H) = 2·N(H2O). For units of 1/(b·cm), multiply by 1e-24.

| State | ρ (g/cm³) | N(H2O) (b·cm)⁻¹ | N(H) (b·cm)⁻¹ |
|---|---|---|---|
| 20 °C, 0.101325 MPa | 0.998207 | 0.033368 (3.3368e22 cm⁻³) | 0.066736 |
| 25 °C, 0.101325 MPa | 0.997048 | 0.033329 | 0.066659 |
| 279 °C, 15.5132 MPa | 0.766046 | 0.025607 | 0.051215 |
| 565 K (291.85 °C), 15.5132 MPa (HZP) | 0.742719 | 0.024828 | 0.049655 |
| 585 K, 15.5132 MPa (HFP core average) | 0.700484 | 0.023416 | 0.046832 |
| 300 °C, 15.5132 MPa | 0.726539 | 0.024287 | 0.048573 |
| 310 °C, 15.5132 MPa | 0.704786 | 0.023560 | 0.047119 |
| 320 °C, 15.5132 MPa | 0.680240 | 0.022739 | 0.045478 |
| 600 K, 15.5132 MPa | 0.661183 | 0.022102 | 0.044204 |

Other densities at 2250 psia:

| Temperature | ρ (g/cm³) |
|---|---|
| 290 °C | 0.746230 |
| 315 °C | 0.692924 |
| 325 °C | 0.666551 |
| 330 °C | 0.651596 |
| T_sat = 344.858 °C (saturated liquid) | 0.594134 |

- **Pressure sensitivity:** 15.5000 instead of 15.5132 MPa changes ρ by only 0.004 %.
- **Stated uncertainty:** "0.0001% at 1 atm in the liquid phase, and 0.001% at other liquid states at pressures up to 10 MPa and temperatures to 423 K", and "generally less than 0.1%" elsewhere.

References: Wagner & Pruß, J. Phys. Chem. Ref. Data 31, 387 (2002); IAPWS R6-95(2016).

---

## 5. Why LWRs are under-moderated

### 5.1 The physics

Source: DOE-HDBK-1019/2-93, Module 3 (NP-03) "Reactivity Coefficients", pp. 25-27.

- **k versus moderator-to-fuel ratio (Fig. 2, p. 25).** k∞ peaks at an optimum Nm/Nu. Below the optimum, resonance escape p falls; above it, thermal utilization f falls. Quote: "If the ratio is above this point, the core is said to be over moderated, and if the ratio is below this point, the core is said to be under moderated."
- **Design choice (p. 25).** Quote: "In practice, water-moderated reactors are designed with a moderator-to-fuel ratio so that the reactor is operated in an under moderated condition."
- **The reason (p. 25).** In an over-moderated core, heating expands the water and lowers Nm/Nu. Quote: "This decrease in Nm/Nu would be a positive reactivity addition, increasing k∞ and further raising power and temperature in a dangerous cycle. If the reactor is under moderated, the same increase in temperature results in the addition of negative reactivity, and the reactor becomes more self-regulating."
- **Sign of the MTC (p. 26).** Quote: "If a reactor is under moderated, it will have a negative moderator temperature coefficient. If a reactor is over moderated, it will have a positive moderator temperature coefficient."
- **Voids (p. 27).** Quote: "This displacement reduces the moderator-to-fuel ratio, and in an under moderated core, results in a negative reactivity addition, thereby limiting reactor power rise."

### 5.2 The requirement

- **US, 10 CFR 50 Appendix A, GDC 11 "Reactor inherent protection":** "The reactor core and associated coolant systems shall be designed so that in the power operating range the net effect of the prompt inherent nuclear feedback characteristics tends to compensate for a rapid increase in reactivity."
- **UK regulator on AP1000 (ONR-GDA-AR-11-005):**
  - para 94, p. 13, cites "the requirement that the Moderator Temperature Coefficient is negative for all possible hot zero power conditions".
  - para 48, p. 7, on burnable absorbers: "They limit the amount of soluble boron required and thereby maintain the desired negative feedback in response to changes in coolant density."

### 5.3 What boron does

- **DOE (p. 31).** Quote: "fixed burnable poisons do not make the moderator temperature reactivity coefficient less negative as chemical shim does." Also: "This property of chemical shim limits the allowable boron concentration because any greater concentration makes the moderator temperature coefficient of reactivity positive." The mechanism is that boron is dissolved in the water, so when the water expands some boron leaves the core too.
- **Measured and computed numbers:**
  - BEAVRS HZP ITC: only −1.75 pcm/°F at 975 ppm and −1.71 pcm/°F at 1405 ppm. The ITC includes Doppler.
  - AP1000 first core at HZP, 1313 ppm (Monte Carlo): MTC −1.12 ± 0.04 pcm/°F, DTC −1.54 pcm/°F, ITC −2.66 pcm/°F. VERA-CS gives −1.50, −1.72 and −3.22 pcm/°F.
  - For contrast, the poison-free hot pin cell gives an MTC of −86.3 pcm/K (MIT, Δk/ΔT). This is a qualitative comparison only, since the conditions differ.
- **Nguyen et al. 2021 (p. 3):** "In the commercial PWRs, the fuel lattice is quite under-moderated mainly due to potentially positive MTC at hot-zero-power (HZP)-BOC condition requiring a high boron concentration".

### 5.4 Numbers: actual versus optimum moderation

| Lattice | Vm/Vf | H/U (cold, 20 °C) | H/U (hot) | Source of geometry |
|---|---|---|---|---|
| VERA 17x17 pin | 1.667 | 4.86 | 3.62 (565 K) | VERA Table 1 |
| VERA 17x17 assembly average (GT water + gap) | 1.950 | 5.69 | 4.23 (565 K) | VERA Tables 1-2 |
| BEAVRS 17x17 pin (0.360-in rod) | 1.926 | 5.59 | 4.15 (0.7406 g/cc) | BEAVRS |
| Nguyen 17x17 FA | 1.977 | - | 4.1 (575 K, 0.72266 g/cc; paper's value, reproduced as 4.11) | Nguyen Table 1 |
| JEFF-15 UOX cell | 1.599 | 4.60 | 3.22 (0.7 × water) | JEFF-15 App. 1 |
| KRITZ-2:1 / 2:13 | 1.168 / 1.700 | 3.44 / 5.01 | - | UAM Tables 10-12 |
| TMI-1 (B&W 15x15) | 1.651 | - | 3.69 (HZP) | UAM Fig. 4 |
| VVER-1000 (hexagonal) | 1.747 | - | 3.86 (HZP) | UAM Fig. 5 |
| Doppler-defect pin (600 K dims) | 1.929 | - | 3.70 (600 K) | mit-crpg model |

(All derived with `lwr_derived.py`. Vm/Vf is the water area over the fuel area, with clad and gap excluded.)

**Optimum:**
- **Nguyen et al. 2021 (5 w/o, HFP, 2D infinite assembly, Serpent 2 / ENDF/B-VII.1):** "For the 5.0 w/o case, the optimal HTU ratio is about 9.0", compared with "the HTU ratio is about 4.1" for the commercial assembly.
  - With the same rod and water density, HTU = 2.08 × Vm/Vf. HTU 9 therefore corresponds to **Vm/Vf ≈ 4.3**, against the actual 1.98 (derived, medium confidence).
  - In other words, the real lattice holds roughly half the water that would maximize k∞.
- **Alam et al. (15 % enriched marine-SMR lattice, preprint):** k∞ peaks at H/HM ≈ 15. The optimum moves to higher H/U as enrichment rises.
- **No source was found that states the cold, 3-4 % optimum Vm/Vf directly.** The pitch scan in the extension can supply this number. Expect it at a Vm/Vf several times the actual 1.67.

**Direct evidence that the actual lattice sits on the under-moderated side:**
- JEFF-15: −30 % water gives Δk∞ = −0.053 at Vm/Vf 1.60.
- KRITZ-2: going from pitch 1.485 to 1.635 cm raises cold k∞ from 1.239 to 1.270.
- Nguyen Table 2: HTU 4.1 / 4.6 / 5.7 / 7.0 for pitch 1.26 / 1.30 / 1.40 / 1.50 cm.

**Suggested framing for the report.** CP-1's graphite lattice was tuned for maximum k, because Fermi needed every bit of reactivity from natural uranium. LWR lattices are deliberately detuned to the under-moderated side of the k∞(Vm/Vf) curve. This guarantees a negative MTC and void coefficient (GDC 11), even at HZP BOC when about 1000-1400 ppm of dissolved boron pushes the MTC toward zero. The enrichment margin (3-5 %) pays for the lost k.

---

## 6. Derived quantities: formulas used

- N(UO2) = ρ·N_A/M(UO2), with M(U) = 1/(w235/M235 + (1 − w235)/M238). U-234 and U-236 are ignored unless they are tabulated.
- Vm/Vf = (p² − π r_co²)/(π r_f²) for a square pitch p. For a hexagonal (triangular-pitch) cell, the cell area is (√3/2) p².
- H/U = N(H)·Vm / (N(U)·Vf). H2O/U is half of that.
- Assembly average (VERA): 21.50² cm² minus 264 rods minus the guide-tube and instrument-tube walls, giving Vm/Vf = 1.950.
- Energy balance for the outlet temperature: Δh = P/ṁ. With 3411 MW and 18,232 kg/s, Δh = 187.1 kJ/kg (205.6 kJ/kg for the core flow alone). Outlet temperatures are then interpolated from NIST h(T) at 15.5132 MPa.
- Implied boron: ppm = 10⁶·m_B/(m_B + m_H2O), from the tabulated atom densities. This gives 977 (BEAVRS Table 17), 1300 (VERA) and 1390 (mit-crpg Doppler model, against the 1400 specified).

---

## 7. Access limitations and items not verified

- **NRC ADAMS (nrc.gov) returned HTTP 403 to automated clients.** No workaround was attempted. As a result:
  - The AP1000 DCD Rev. 19 Tier 2 Table 4.1-1 (ML11171A443) values are listed but **low confidence**. These are 3400 MWt, Tin/Tout about 535/610 °F, 168-in active length, pellet 0.3225 in and clad 0.0225 in.
  - The NRC Westinghouse Technology Systems Manual Sec. 2.1 (ML11223A207) was not read.
  - Check both in a browser before citing.
- **Mosteller's specification LA-UR-06-2968 was not obtained** (mcnp.lanl.gov refused connections). The geometry comes from the mit-crpg transcription; the k values come from the primary LA-UR-07-0922.
- **VERA Rev. 4** is reachable at corephysics.com; the casl.gov link listed on vera.ornl.gov is dead. Rev. 2 is on OSTI.
- **Other blocked or failed sites:** ecfr.gov (govinfo.gov used instead), pnnl.gov, sciencedirect.com, epj-conferences.org and one IAEA document (404).
- **Textbooks** (Lamarsh & Baratta; Duderstadt & Hamilton; Stacey): standard treatments of this topic, but chapter and page locators were not verified.

---

## 8. Sources (BibTeX keys as in `lwr_specs.json`)

**Benchmark specifications:**
- `Horelik2018BEAVRS`: BEAVRS rev. 2.0.2, MIT CRPG. https://crpg.mit.edu/wp-content/uploads/2024/07/BEAVRS_2.0.2_spec.pdf (the recommended citation is `Horelik2013BEAVRS`, M&C 2013).
- `Godfrey2014VERA`: VERA Core Physics Benchmark Progression Problem Specifications, Rev. 4, CASL-U-2012-0131-004. https://corephysics.com/docs/CASL-U-2012-0131-004.pdf
- `Godfrey2013VERA`: Rev. 2, CASL-U-2013-0281-000. https://www.osti.gov/servlets/purl/3015560
- `Lawing2022VERABWR`: VERA BWR Progression Problems, PHYSOR 2022. https://www.osti.gov/servlets/purl/1890346
- `Rowlands1999JEFF15`: LWR Pin Cell Benchmark Intercomparisons, JEFF Report 15. https://www.oecd-nea.org/science/docs/pubs/pin_cell.pdf
- `Mosteller2007Doppler`: LA-UR-07-0922. https://www.osti.gov/servlets/purl/986512
- `Mosteller2006Spec` (not retrieved).
- `Mosteller1991NSE`: Nucl. Sci. Eng. 107, 265 (1991).
- `MITCRPGDoppler`: https://github.com/mit-crpg/benchmarks/blob/master/doppler-defect/make_inputs.py
- `Ivanov2013UAM`: NEA/NSC/DOC(2013)7. https://www.oecd-nea.org/upload/docs/application/pdf/2020-01/nsc-doc2013-7.pdf
- `NEA2023UAMResults`: NEA/NSC/R(2021)5. https://www.oecd-nea.org/upload/docs/application/pdf/2023-05/nea_nsc_r_2021_5.pdf

**Plant and design documents:**
- `Shaw2022ORNL`: ORNL/TM-2021/2330. https://info.ornl.gov/sites/publications/Files/Pub170807.pdf
- `HSE2008AP1000`: https://www.onr.org.uk/media/documents/gda/reports/ap1000public.pdf
- `ONR2011AP1000`: ONR-GDA-AR-11-005. https://www.onr.org.uk/media/u4lfr3hq/ap1000-fcd-onr-gda-ar-11-005-r-rev-0.pdf
- `Franceschini2014NEI`: https://westinghousenuclear.com/media/3y3gcekh/simulation-of-ap1000-first-core-with-vera.pdf
- `Westinghouse2011AP1000DCD` (not accessible): https://www.nrc.gov/docs/ML1117/ML11171A443.pdf
- `RoubenCANDU`: https://canteach.candu.org/Content%20Library/20031101.pdf

**Physics and design analysis:**
- `Motta2015Zr`: Annu. Rev. Mater. Res. 45, 311 (2015). doi:10.1146/annurev-matsci-070214-020951
- `Nguyen2021TOP`: Sci. Rep. 11, 12891 (2021). doi:10.1038/s41598-021-92350-5
- `Kazimi2006MIT`: MIT-NFC-PR-082. https://digital.library.unt.edu/ark:/67531/metadc880077/m2/1/high_res_d/876439.pdf
- `Alam2018Marine` (preprint): https://api.repository.cam.ac.uk/server/api/core/bitstreams/2a90a869-fdbc-44a4-b999-00dba3691d92/content
- `DOE1993Hdbk`: DOE-HDBK-1019/2-93. https://www.osti.gov/servlets/purl/10144945

**Regulation and water properties:**
- `CFR10Part50AppA`: https://www.govinfo.gov/content/pkg/CFR-2025-title10-vol1/xml/CFR-2025-title10-vol1-part50-appA.xml
- `Wagner2002IAPWS95`: doi:10.1063/1.1461829
- `IAPWS2016R695`: http://www.iapws.org/relguide/IAPWS-95.html
- `NISTWebBookFluid`: https://webbook.nist.gov/chemistry/fluid/

**Textbooks (locators not verified):** `Lamarsh2001`, `Duderstadt1976`, `Stacey2007`.
