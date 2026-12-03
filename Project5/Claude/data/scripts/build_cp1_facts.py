"""Build cp1_facts.json, cp1_facts.md and fermi1952_table1_approach.csv from the
transcriptions of Fermi (1952) and Reed (2015) made for the PHYS250 HW5 extension.

usage: python build_cp1_facts.py <output_research_dir>

All numbers below were transcribed by reading 200/400-dpi renders of every page of
Materials/Fermi_on_CP1_details.pdf (journal page = PDF page + 534) and the text of
"The Physics of the Manhattan Project" (3rd ed.); printed page numbers were confirmed
with pdftotext on the Reed PDF.  'derived' facts come from cp1_derived_checks.py and
course_xs_checks.py in this directory.
"""
import csv
import json
import os
import sys

OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
SCRIPTS = os.path.dirname(os.path.abspath(__file__))

FERMI = "Fermi1952"
REED = "Reed2015"
HW = "PHYS250-HW5"
SL = "PHYS250-slides"
SUB = "PHYS250-subroutines"
U235 = "PHYS250-u235fission"
DER = "derived"


def fl(p, extra=""):
    """Fermi locator: journal page and PDF page of Materials/Fermi_on_CP1_details.pdf."""
    s = f"Fermi, Am. J. Phys. 20, p. {p} (PDF p. {p - 534})"
    return s + (f", {extra}" if extra else "")


def rl(p, extra=""):
    s = f"Reed, Physics of the Manhattan Project, 3rd ed., printed p. {p}"
    return s + (f", {extra}" if extra else "")


facts = []


def F(topic, quantity, value, unit, source, locator, quote, confidence):
    d = {"topic": topic, "quantity": quantity, "value": value}
    if unit:
        d["unit"] = unit
    d["source"] = source
    d["locator"] = locator
    if quote:
        d["quote"] = quote
    d["confidence"] = confidence
    facts.append(d)


# ---------------------------------------------------------------- 1. lattice
T = "CP-1 lattice and bricks"
F(T, "Lattice cell (cube) side", "8.25 (8 1/4)", "in", FERMI, fl(536, "General Description of the Pile"),
  "Except for a small fraction near the surface of the pile the lattice cell is a cube of 8.25 inches side.", "high")
F(T, "Lattice cell side quoted in metric (abstract)", "about 21", "cm", FERMI, fl(536, "abstract"),
  "The uranium was distributed through the graphite mass in lumps partly of metal and partly of oxide arranged in a cubic lattice array with about 21-cm cell side.", "high")
F(T, "Lattice cell side, exact conversion", "20.955", "cm", DER, "8.25 in x 2.54 cm/in", None, "high")
F(T, "Same cell side for oxide and metal lattices", "8 1/4 in for both the metal-bearing and the UO2 lattice", "in", FERMI, fl(537),
  "The greatest part of the volume was occupied by a lattice having the same cell side of 8 1/4 inches with lumps of pressed UO2 weighing about 2140 g.", "high")
F(T, "Unit-cell volume", "0.324 cu ft (exact: (8.25/12)^3 = 0.3250 ft^3 = 9202 cm^3)", "ft^3", FERMI, fl(548, "Appendix I, Construction of the Pile"),
  "The unit cell of the graphite-uranium lattice has a side of 8 1/4 in. and a volume of 0.324 cu ft.", "high")
F(T, "Layer (brick) thickness", "4 1/8 (approximately); 2 layers = 8 1/4 in = one lattice pitch", "in", FERMI, fl(537, "Measurements Performed During the Construction") + "; also p. 549",
  "The first column indicates the height of the structure expressed in number of layers (each layer approximately 4 1/8 in.).", "high")
F(T, "Vertical placement of lumps", "lumps only in every other layer: a layer of dead (uranium-free) graphite between two lump-bearing layers", "", FERMI, fl(550, "Appendix I, Construction of the Pile"),
  "The lattice is maintained in the vertical direction by inserting between two oxide bearing layers a layer of dead graphite.", "high")
F(T, "Same layering in the exponential test piles", "15 uranium-bearing layers (4 1/8 in high) alternating with 15 solid-graphite layers; lattice unit 8.25 in = distance between two [uranium-bearing] layers", "", FERMI, fl(543, "Appendix I, exponential piles"),
  "The lattice structure measured 99 in.x99 in.x123 3/4 in., and consisted of 15 layers (each 4 1/8 in. high) of graphite bearing uranium, alternating with 15 layers of solid graphite. ... The fundamental lattice constant (also equal to the distance between two layers of the pile) is taken as the unit of length, and in the piles to be described, is equal to 8.25 in.", "high")
F(T, "Machined brick dimensions", "4 1/8 x 4 1/8 x 16 1/2 (10.48 x 10.48 x 41.91 cm)", "in", FERMI, fl(548) + " to p. 549",
  "In order to achieve this lattice the graphite bricks were machined to a cross section of 4 1/8 x 4 1/8 in. and were cut to a length of 16 1/2 in.", "high")
F(T, "Brick vs lattice geometry", "brick length 16 1/2 in = 2 lattice pitches; width/height 4 1/8 in = half a pitch; brick volume (4601 cm^3) = half a cell", "", DER,
  "cp1_derived_checks.py (from Fermi pp. 548-549 dimensions)", None, "high")
F(T, "Raw graphite and machining tolerances", "bars 4 1/4 x 4 1/4 in, 17-50 in long; surfaces +/-0.005 in, length +/-0.020 in; ~14 tons machined per 8-h day", "", FERMI, fl(547, "Machining of Graphite") + " to p. 548",
  "The graphite is received from the manufacturer in bars of 4 1/4x4 1/4-in. cross section and in lengths from 17 in. to 50 in. ... The surfaces were held to +/-0.005 inch and the length to +/-0.020 inch. ... About 14 tons of material could be prepared in this way per 8-hour working day.", "high")
F(T, "Number of graphite bricks", "40,000", "bricks", FERMI, fl(548), "In all 40,000 bricks were required.", "high")
F(T, "Holes drilled for oxide lumps", "22,000 holes of 3 1/4-in diameter with shaped bottoms", "", FERMI, fl(548),
  "A further graphite machining operation was the drilling of the 3 1/4-in. diameter holes with shaped bottoms, which were required to permit the insertion of the UO2 briquettes into the graphite. ... A total of 22,000 holes were drilled.", "high")
F(T, "Cell types (lump + graphite combinations)", "Metal-AGOT; AGOT Br+AGOT (UO2 pseudosphere in drilled AGOT brick + undrilled AGOT); Sp Br+Sp (UO2 pseudosphere in Speer); AGOT Bl+Sp (U3O8 pseudosphere in drilled AGOT brick + undrilled Speer)", "", FERMI, fl(550),
  "Metal-AGOT. Uranium metal cylinders combined with the highest quality AGOT graphite. AGOT Br+AGOT. 3 1/4-in. pseudosphere of UO2 inserted in an AGOT graphite brick and combined with undrilled AGOT bricks to make up the lattice. Sp Br+Sp. 3 1/4-in. pseudosphere of UO2 inserted in a Speer graphite brick and combined with undrilled Speer bricks to make up the lattice. AGOT Bl+Sp. 3 1/4-in. pseudosphere of U3O8 inserted in a drilled brick of AGOT graphite and combined with undrilled Speer bricks to make up the lattice.", "high")
F(T, "Planned number of lattice cells", "about 22,300 (lattice sphere of 12-ft radius, 7200 cu ft)", "cells", FERMI, fl(549),
  "The graphite-uranium lattice was expected to occupy a sphere of 12-ft radius and have a total volume of 7200 cu ft and hence about 22,300 cells were expected to be included in the structure.", "high")

# ---------------------------------------------------------------- graphite
T = "CP-1 graphite"
F(T, "Total graphite in pile", "771,000 lb = 385.5 (short) tons = 349.7 metric t", "lb", FERMI, fl(549, "Appendix I, Table VIII 'Graphite in pile'"),
  "771,000=385.5 tons", "high")
F(T, "Graphite by brand (Table VIII)", "National Carbon AGOT 510,000; Speer Graphite Co. 145,000; U.S. Graphite Co. 'U.S.' 32,000; National Carbon AGX 60,000; AGX+Speer (pier only) 24,000", "lb", FERMI,
  fl(549, "Appendix I, Table VIII"), None, "high")
F(T, "Graphite density", "AGOT 1.62; Speer 1.54", "g/cm^3", FERMI, fl(544, "Piles No. 18 and No. 27"),
  "The value of the migration length, L (Eq. (5a)), can be estimated knowing the graphite density (1.54) and the cadmium ratio. ... For AGOT graphite, density 1.62 g/cc, ...", "high")
F(T, "Graphite density used by Reed", "1.62 (n ~ 8.13e28 m^-3)", "g/cm^3", REED, rl(103, "Sect. 3.2"),
  "The density of graphite is 1.62 g/cm3, for which n ~ 8.13 x 10^28 m^-3.", "high")
F(T, "Absorption cross section of best AGOT lots (T 10, T 11)", "0.00484 and 0.00479 x 1e-24 cm^2 (4.84, 4.79 mb)", "b", FERMI, fl(547, "Appendix I, Table VII"),
  "It will be noted that the best graphites measured were T 10 and T 11.", "high")
F(T, "Absorption cross section by brand (Table VII)", "AGOT lots 4.79-5.18 mb; Speer 5.41-5.63 mb; U.S. 6.38 mb; AGX 6.68 mb", "mb", FERMI, fl(547, "Appendix I, Table VII"), None, "high")
F(T, "Thermal diffusion length of the graphites (Table VII, corrected to 1.600 g/cc)", "AGOT 49.7-51.7 cm; Speer 47.9-48.6 cm; U.S. 44.8 cm; AGX 43.8 cm", "cm", FERMI, fl(547, "Appendix I, Table VII"), None, "high")
F(T, "sigma_a from diffusion length", "sigma_a = 12.8e-24 / L_1.6^2 (cm^2, L in cm, density 1.600 g/cc)", "", FERMI, fl(547, "Measurements (sigma-piles)"),
  "Column 3 gives the diffusion length corrected to a density of 1.600 grams/cc, and Column 4 gives the cross section calculated from the formula sigma_a = 12.8x10^-24 / L_1.6^2.", "high")
F(T, "Radial placement by quality", "T 10, T 11 (+ some T 14) in the core; other AGOT in a rough sphere around it; Speer SP 2/SP 2' outside; U.S. and AGX (GX 2) at the very outside", "", FERMI, fl(547),
  "These lots and some T 14 were used for the core of the pile. The rest of the AGOT formed a rough sphere around this. SP 2 and SP 2' graphite was placed outside this. At the very outside of the pile US and GX 2 graphite was used interchangeably.", "high")
F(T, "Use of U.S. and AGX graphite", "mostly in the outer shell of dead graphite", "", FERMI, fl(549),
  "The US and AGX brands had dimensions somewhat different than the majority of the graphite and since they are of lower quality they were mostly used in the outer shell of dead graphite.", "high")
F(T, "Why low-absorption graphite goes at the center", "absorption effect scales with the square of the neutron density", "", FERMI, fl(545, "Graphite Cross-Section Measurements"),
  "First, if there is too much absorption in the graphite a chain reaction may be impossible or may require dimensions too large to be practical, and secondly, since the effect of the absorption is proportional to the square of neutron density the use of low cross-section material near the center will reduce the size of the structure.", "high")
F(T, "Brands measured", "AGX (National Carbon), US (U.S. Graphite Co.), Speer (Speer Graphite Co.), nine lots of AGOT (National Carbon)", "", FERMI, fl(545),
  "These were AGX (National Carbon Company), US (U. S. Graphite Company), Speer (Speer Graphite Company), and nine different lots of AGOT (National Carbon Company) graphite.", "high")
F(T, "Purity as the main difficulty", "procurement of pure graphite and uranium", "", FERMI, fl(536),
  "The exceptionally high purity requirements of graphite and uranium which were needed in very large amounts probably made the procurement of suitable materials the greatest single difficulty in all the development.", "high")

# ---------------------------------------------------------------- 2. lumps
T = "CP-1 uranium lumps"
F(T, "Metal lumps (Table IX)", "2 1/4-in cylinders; 6.0 lb (2722 g) each; 18 g/cm^3; 2060 pieces; 12,400 lb total", "", FERMI, fl(550, "Appendix I, Table IX 'Uranium in pile'"),
  "2 1/4-in. cylinder | Metal | 6.0 lb | 18 g/cm3 | 2060 | 12,400 lb", "high")
F(T, "UO2 pseudospheres (Table IX)", "3 1/4-in pseudospheres; 4.72 lb (2141 g); 6.10 g/cm^3; 14,840 pieces; 70,000 lb", "", FERMI, fl(550, "Table IX"),
  "3 1/4-in. pseudosphere | UO2 | 4.72 | 6.10 | 14,840 | 70,000", "high")
F(T, "U3O8 pseudospheres (Table IX)", "3 1/4-in pseudospheres; 3.99 lb (1810 g); 5.17 g/cm^3; 1200 pieces; 4790 lb", "", FERMI, fl(550, "Table IX"),
  "3 1/4-in. pseudosphere | U3O8 | 3.99 | 5.17 | 1200 | 4790", "high")
F(T, "UO2 3-in cylinders (Table IX)", "4.56 lb (2068 g); 6.14 g/cm^3; 540 pieces; 2460 lb", "", FERMI, fl(550, "Table IX"),
  "3-in. cylinder | UO2 | 4.56 | 6.14 | 540 | 2460", "high")
F(T, "U3O8 3-in cylinders (Table IX)", "3.97 lb (1801 g); 5.20 g/cm^3; 840 pieces; 3340 lb", "", FERMI, fl(550, "Table IX"),
  "3-in. cylinder | U3O8 | 3.97 | 5.20 | 840 | 3340", "high")
F(T, "Total uranium lumps (Table IX)", "19,480 lumps; 92,990 lb = 46.5 (short) tons = 42.2 metric t of metal + oxides (UO2 72,460 lb; U3O8 8,130 lb; metal 12,400 lb)", "", FERMI, fl(550, "Table IX"),
  "19,480 | 92,990=46.5 tons", "high")
F(T, "Pseudosphere and 3-in cylinder shapes", "pseudosphere = cylinder 3 1/4 in dia x 3 1/4 in high with edges cut off at 45 deg; '3-in. cylinder' = height = diameter = 3 in", "", FERMI, fl(549),
  "The designation 3 1/4-in. pseudosphere indicates pressings which were cylinders of 3 1/4 in. diameter and 3 1/4 in. height, but which had the edges cut off at 45 deg so that they were roughly spherical. The designation 3-in. cylinder means a cylinder of height and diameter of 3 in.", "high")
F(T, "UO2 lump mass (main text)", "about 2140", "g", FERMI, fl(537), "...with lumps of pressed UO2 weighing about 2140 g.", "high")
F(T, "UO2 pseudosphere mass in exponential Pile 18", "2143 g average; Mallinckrodt ether-purified UO2; spacing 8.25 in", "g", FERMI, fl(543, "Pile No. 18"),
  "The structure of this pile consisted of a cubic lattice of pressed UO2 (Mallinckrodt ether purified) pseudo-spheres (average weight 2143 g) in Speer graphite. The lattice spacing was 8.25 inches, and the ratio of the weight of graphite to that of uranium per cell was 6.4.", "high")
F(T, "Densities of pressed oxide and cast metal", "pressed UO2 6.1; cast U metal 18", "g/cm^3", FERMI, fl(542, "Determination of the Reproduction Factor"),
  "From such pile experiments the optimum cell constants have been determined for pressed UO2 (density=6.1 g/cm3) and cast uranium metal (density=18 g/cm3)...", "high")
F(T, "Metal lump mass and origin", "6 lb; metal from Westinghouse, Metal Hydrides and Ames", "lb", FERMI, fl(537),
  "The metal lumps used weighed 6 pounds and consisted of metals of various origins (Westinghouse, Metal Hydrides, and Ames).", "high")
F(T, "Metal lumps of exponential Pile 29", "cast cylinders 2 1/4-in diameter, ~2.7 kg each (Metal Hydrides); graphite-to-uranium ratio 5.1", "", FERMI, fl(544, "Pile No. 29"),
  "The uranium metal (from Metal Hydrides) was in the form of cast cylinders, 2 1/4-in. diameter, weighing approximately 2.7 kg each. The graphite-to-uranium ratio was 5.1.", "high")
F(T, "Metal cylinder length (not stated in source)", "~2.3 in (5.9 cm), from 6.0 lb at 18 g/cm^3 and 2.25-in diameter (L/D ~ 1)", "in", DER, "cp1_derived_checks.py", None, "medium")
F(T, "Total metal available", "about 6 tons", "tons", FERMI, fl(536) + "; p. 537",
  "Since only a relatively small amount of metal (about six tons) was available and since our graphite was of various brands of different purity ...", "high")
F(T, "Oxide pressing", "loose dry UO2 powder pressed in a split tool-steel die with a hydraulic press, 150-175 tons force; 400-500 briquettes per press per 8-h day; die lubricant 0.5 wt% stearic acid in acetone", "", FERMI, fl(547, "Pressing of Uranium Oxide"),
  "The greater part of the pile contains uranium dioxide lumps which were fabricated by compressing loose dry UO2 powder in a die with a hydraulic press. ... The force used in making the briquettes was in the range of 150 to 175 tons.", "high")
F(T, "Die cavity for pseudospheres (Fig. 4 dimensions)", "bore 3 7/32 in; cavity length 3 7/32 in; flat end faces 1.605 in diameter; 45 deg chamfers", "in", FERMI, fl(548, "Fig. 4 'Die for pressing uranium oxide pseudospheres'"), None, "medium")
F(T, "Volume and equivalent-sphere radius of a UO2 pseudosphere", "2141 g / 6.10 g/cm^3 = 351 cm^3 -> r_eq = 4.38 cm; geometric 3 1/4-in pseudosphere with Fig. 4 proportions ~349 cm^3", "cm", DER, "cp1_derived_checks.py", None, "high")
F(T, "Volume and equivalent-sphere radius of a metal lump", "2722 g / 18 g/cm^3 = 151 cm^3 -> r_eq = 3.31 cm", "cm", DER, "cp1_derived_checks.py", None, "high")
F(T, "Uranium element content", "U mass fraction 0.8815 (UO2), 0.8480 (U3O8); total U ~37.7 metric t in the 19,480 lumps", "t", DER, "cp1_derived_checks.py", None, "medium")
F(T, "Where metal vs oxide was used", "metal lumps (with the highest-quality AGOT) toward the center; UO2 lattice filled most of the volume; U3O8/Speer combinations further out (inferred: no sentence states the metal radius explicitly)", "", FERMI, fl(536) + "; pp. 537, 547, 549-550",
  "...it had been planned originally to construct the pile in an approximately spherical shape, putting the best materials as near as possible to the center.", "medium")
F(T, "Importance ('statistical') weight of each lattice type (main-text Table III)", "Metal 39.2%; AGOT oxide (printed 'AGOT Brown AGOT') 53.5%; Speer 6.6%; U.S. live 0.5%; dead 0.2%", "%", FERMI, fl(540, "main-text Table III"),
  "One can prove easily that the statistical weight of each component lattice is in first approximation proportional to its volume multiplied by the mean square density of neutrons over the volume occupied by the given lattice type.", "high")
F(T, "Graphite-to-uranium weight ratio per cell", "6.4 (UO2 lattices, Piles 18 and 27); 5.1 (metal lattice, Pile 29)", "", FERMI, fl(543) + "; p. 544; Appendix I Table VI p. 545",
  "...the ratio of the weight of graphite to that of uranium per cell was 6.4.", "high")
F(T, "Check of the 6.4 ratio", "(9202 - 351) cm^3 x 1.54 g/cm^3 / 2143 g = 6.36, so 'uranium' means the whole UO2 lump; with AGOT density 1.62 it would be 6.69", "", DER, "cp1_derived_checks.py", None, "medium")

# ---------------------------------------------------------------- 3. pile shape
T = "CP-1 pile geometry"
F(T, "Shape as built", "flattened rotational ellipsoid, polar (vertical) radius 309 cm, equatorial radius 388 cm", "cm", FERMI, fl(536, "abstract and General Description") + "; p. 540",
  "The present structure may be roughly described as a flattened rotational ellipsoid having the polar radius 309 cm and the equatorial radius 388 cm. (See Fig. 1.)", "high")
F(T, "Effective radius of the structure", "355", "cm", FERMI, fl(540, "Comparison of Expected and Observed Critical Dimensions"),
  "Formula (1) gives then as effective radius of the structure, R=355 cm.", "high")
F(T, "Effective radius of an ellipsoid (Eq. 1)", "3/R_eff^2 = 1/a^2 + 1/b^2 + 1/c^2 (a, b, c semi-axes); check: a=b=388, c=309 -> 355.3 cm", "", FERMI, fl(538, "Eq. (1)"),
  "...the intensity at the center being proportional to the square of an effective radius R_eff given by the formula 3/R_eff^2 = 1/a^2 + 1/b^2 + 1/c^2, (1) where a, b, and c are the semi-axes of the ellipsoid.", "high")
F(T, "Layers actually built", "57 (57 x 4 1/8 in = 19.6 ft = 597 cm high)", "layers", FERMI, fl(538),
  "The actual construction was carried in this way to the 57th layer, about one layer beyond the critical dimensions.", "high")
F(T, "Critical layer", "about the 56th layer from the R_eff^2/A extrapolation (p. 538); p. 549 says the chain-reacting condition 'was reached at the 57th layer'", "", FERMI, fl(538) + "; p. 549",
  "It is seen instead that the values listed in column four decrease steadily and converge to zero at about the 56th layer. ... however, the chain-reacting condition was reached at the 57th layer.", "high")
F(T, "Planned shape", "sphere of maximum radius 13 ft (26-ft diameter) inscribed in a cube of side 24 ft 2 in (sphere truncated at the sides); ~75 layers would have been needed", "", FERMI, fl(549),
  "The structure was planned as a sphere of maximum radius of 13 ft; the choice of a sphere being necessary because of the fact that probably not sufficient material would be available for any other shape which would be chain reacting. ... The cube in which the sphere is inscribed has a side of 24 ft 2 in. ... The 26-ft diameter sphere would have required that about 75 layers of the 4 1/8-in. thick bricks would be piled up", "high")
F(T, "Planned dead-graphite shell", "printed as '1 in.' thick (13-ft sphere minus 12-ft lattice sphere implies ~1 ft)", "", FERMI, fl(549),
  "As planned the sphere was to have a shell 1 in. thick on the outside made up of graphite without uranium or so-called dead graphite.", "medium")
F(T, "Why the pile ended up flattened", "criticality reached before the sphere was complete; top layers made smaller than the planned sphere", "", FERMI, fl(536),
  "It happened actually that the critical conditions were reached before the sphere was completed and construction was interrupted about one layer above the critical dimensions. For the same reason the top layers of the pile were made appreciably smaller than would correspond to the spherical shape originally planned.", "high")
F(T, "Half-widths of the stepped outline (Fig. 1 labels, bottom to top)", "2.6, 6.2, 8.6, 10.3, 11.7, 12.1, 11.7, 9.3, 6.8 ft (widest, 12.1 ft, at mid-height)", "ft", FERMI,
  fl(537, "Fig. 1 'Vertical cross section of the pile, showing the equivalent ellipsoid'"), None, "medium")
F(T, "Support structure", "graphite on a wooden framework resting on the floor at its lowest point; graphite pier supports the side through which the control rods pass", "", FERMI, fl(536) + "; p. 549",
  "The graphite is supported on a wooden structure and rests on the floor on its lowest point. ... The first of these was a wooden framework in which the sphere was inscribed, and secondly, a graphite pier which supports the side of the sphere through which the control rods pass.", "high")
F(T, "Balloon-fabric envelope", "built inside a rubberized balloon-fabric tent so it could be evacuated; evacuation proved unnecessary", "", FERMI, fl(537) + "; p. 549",
  "For this reason the pile was constructed inside a tent of rubberized balloon fabric that in case of need could have been sealed and evacuated. ... It turned out, however, that evacuation was not necessary", "high")
F(T, "Pile volume used for power calibration", "1.95e8", "cm^3", FERMI, fl(541, "Energy Emitted by the Pile"), "We have assumed V=1.95x10^8 cc.", "high")
F(T, "Ellipsoid volume check", "4/3 pi (388)^2 (309) = 1.949e8 cm^3 ~ 21,200 lattice cells", "cm^3", DER, "cp1_derived_checks.py", None, "high")
F(T, "Slots", "10 slots through the pile, 3 near the center for control and safety rods; one row of uranium-bearing bricks near the center can be pushed out (sample removal)", "", FERMI, fl(550),
  "A total of 10 slots passing completely through the pile were provided. Three of these near the center are used for the control and safety rods, the remainder being available for experimental purposes.", "high")
F(T, "Place and date", "West Stands Laboratory; built October-November 1942; first operated December 2, 1942", "", FERMI, fl(536),
  "The pile was constructed in the West Stands Laboratory during the months of October and November 1942 and was operated for the first time on December 2, 1942", "high")

# ---------------------------------------------------------------- reactivity
T = "CP-1 reactivity"
F(T, "k_eff of the completed pile with all cadmium removed", "about 1.0006 (excess reactivity ~6e-4)", "", FERMI, fl(538),
  "When all the cadmium is removed the effective reproduction factor of the structure is about 1.0006.", "high")
F(T, "Laplacian and mean k inferred from the critical size", "nabla^2 = 78.3e-6 cm^-2 = (pi/355 cm)^2; average reproduction factor about 1.054", "", FERMI, fl(540),
  "This value of the radius corresponds to a nabla^2 of 78.3x10^-6 cm^-2 and to an average reproduction factor of about 1.054.", "high")
F(T, "Importance-weighted Laplacian from exponential experiments", "73.4e-6 cm^-2 (vs 78.3e-6 observed)", "cm^-2", FERMI, fl(540, "main-text Table III"),
  "The weighted average of nabla^2 is 73.4 instead of the value of 78.3 as estimated from the critical dimensions.", "high")
F(T, "Bias of exponential-pile k values", "true k probably 0.003-0.004 higher than the exponential-pile values", "", FERMI, fl(540) + " to p. 541",
  "This is an indication that the values of nabla^2 and of the reproduction factors as calculated from exponential experiments have been slightly underestimated, the correct values being probably about 0.003 or 0.004 higher than the published values.", "high")
F(T, "Definition of the lattice Laplacian", "nabla^2 n = alpha n, alpha = 'Laplacian of the lattice' (larger = better)", "", FERMI, fl(537, "footnote 1"),
  "The neutron density n varies approximately according to the equation nabla^2 n = an, where a is a constant depending on the physical and geometrical structure of the lattice. The value of a is called the Laplacian of the lattice and is denoted by nabla^2. Larger values of nabla^2 correspond to a better structure.", "high")
F(T, "Critical-size relation used numerically", "k - 1 = L^2 nabla^2, critical when nabla^2 = (pi/R_eff)^2 (examples: 700 x 42.8e-6 = 0.03; 712 x 45e-6 -> k = 1.032)", "", FERMI, fl(545) + "; p. 544",
  "...or an increase in the reproduction factor for metal over dioxide (L^2 estimated to be 700 cm^2) of 700x42.8x10^-6=0.03.", "high")
F(T, "Migration area implied for the whole pile", "L^2 = 0.054 / 78.3e-6 = 690 cm^2", "cm^2", DER, "cp1_derived_checks.py", None, "medium")
F(T, "Bare critical radii implied by the Laplacians", "pi/sqrt(nabla^2): weighted 73.4e-6 -> 367 cm (observed 355 cm); metal 101.7e-6 -> 312 cm; UO2/AGOT 59e-6 -> 409 cm; UO2/Speer 45e-6 -> 468 cm", "cm", DER, "cp1_derived_checks.py", None, "medium")

# ---------------------------------------------------------------- 4. exponential piles
T = "Exponential piles and measured k"
F(T, "Metal lattice reproduction factor (main text)", "k = 1.067, nabla^2 = 101.7e-6 cm^-2", "", FERMI, fl(537),
  "An exponential experiment performed on the metal lattice had given for it a reproduction factor of 1.067 and nabla^2=101.7x10^-6 cm^-2.", "high")
F(T, "UO2 (AGOT) lattice reproduction factor (main text)", "k = 1.039, nabla^2 = 59e-6 cm^-2", "", FERMI, fl(537),
  "The reproduction factor for this lattice had been measured in a previous exponential experiment and had been found to be 1.039 with a nabla^2=59x10^-6 cm^-2.", "high")
F(T, "Appendix I Table VI, Pile 18", "UO2 in Speer; graphite/U 6.4; Cd ratio 6.32; thermal utilization 0.866; b = 62.74 cm; 1e6/c^2 = 45 cm^-2; L^2 = 712 cm^2; k = 1.032", "", FERMI, fl(545, "Appendix I, Table VI 'Results of measurements upon test piles'"), None, "high")
F(T, "Appendix I Table VI, Pile 27", "UO2 in AGOT; graphite/U 6.4; Cd ratio 6.67; thermal utilization 0.869; b = 64.52 cm; 1e6/c^2 = 58.9 cm^-2; L^2 = 666 cm^2; k = 1.039", "", FERMI, fl(545, "Appendix I, Table VI"), None, "high")
F(T, "Appendix I Table VI, Pile 29", "metal in AGOT (lots 10, 11); graphite/U 5.1; Cd ratio 6.56; thermal utilization 0.871; b = 71.10 cm; 1e6/c^2 = 101.2 cm^-2; L^2 = 700 cm^2; k = 1.07", "", FERMI, fl(545, "Appendix I, Table VI"), None, "high")
F(T, "Metal-lattice k derivation", "k = 1.04 + 0.03 = 1.07 (Laplacian gain 42.8e-6 cm^-2 over the oxide control Pile 28)", "", FERMI, fl(545),
  "This gives an improvement of 42.8x10^-6 cm^-2 in the value of nabla^2 compared to Pile No. 28, or an increase in the reproduction factor for metal over dioxide (L^2 estimated to be 700 cm^2) of 700x42.8x10^-6=0.03. Therefore, k for the uranium metal lattice in AGOT graphite is k=1.04+0.03=1.07.", "high")
F(T, "AGOT vs Speer graphite", "+0.7% in k", "", FERMI, fl(544),
  "Thus, the use of AGOT in place of Speer graphite gives an increase in the reproduction factor of 0.7 percent.", "high")
F(T, "Pile 18 analysis", "b = 62.74 cm from positions 4 and 10 (125.8 cm apart); effective side a = 256.9 cm; 1/c^2 = 2pi^2/a^2 - 1/b^2 = 45e-6 cm^-2, c = 149 cm; text prints 'L^2 = 7.2 cm^2' (Table VI: 712)", "", FERMI, fl(543) + " to p. 544",
  "With the distance between positions 4 and 10 equal to 125.8 cm, we obtain for the exponential relaxation distance (Eq. (6a)) b=62.74 cm. The effective side of the pile was estimated to be a=256.9 cm.", "high")
F(T, "Pile 27 analysis", "b = 64.52 cm; 1/c^2 = 58.9e-6 cm^-2; c = 130 cm; AGOT 1.62 g/cc; Cd ratio 6.67; L^2 = 666 cm^2; k = 1.039", "", FERMI, fl(544),
  "From these results we calculate b=64.52 cm, 1/c^2=58.9x10^-6 cm^-2, and c=130 cm. For AGOT graphite, density 1.62 g/cc, and a cadmium ratio from Table I equal to 6.67, L^2 is estimated to be L^2=666 cm^2. From these values we obtain for the reproduction factor k=1.039.", "high")
F(T, "Pile 29 sandwich method", "4 oxide layers (x = 6-9) of Pile 27 replaced by metal layers, A = 83.82 cm (4 lattice units); R_o = I4/I10 = 7.021 (Pile 28), R_m = 6.219 (Pile 29); ln(R_o/R_m) = A/b_o - A/b_m (7a) with b_o = 64.472 cm -> b_m = 71.10 cm (8a)", "", FERMI, fl(544) + " to p. 545",
  "...the pile was constructed in the form of a sandwich in which four oxide bearing layers (at the planes x-6, 7, 8, 9) of Pile No. 27 were replaced with four metal-bearing layers in the same lattice.", "high")
F(T, "Exponential-pile construction", "lattice 99 x 99 x 123 3/4 in (12 x 12 x 15 cells) on a 16-in AGX base; four ~0.5-g Ra-Be sources grouped as two 1-g sources halfway from center to edge; top and sides covered with cadmium; indium foils in nickel holders (A_ni) or cadmium covers (A_cd)", "", FERMI, fl(543),
  "A pile was constructed on a base (AGX graphite), 16 in. high, in the top layer of which a source channel was placed. Four (Ra+Be) fast neutron sources, each of approximately 0.5 g, were used, and these were divided into two closely equivalent 1 g sources. ... the top and sides of the piles were covered with cadmium sheet.", "high")
F(T, "k-relaxation-length relation (Eqs. 3a-5a, as printed)", "K = [1 - (lambda*Lambda/3 + r0^2/4)(1/b^2 - 2pi^2/a^2)] (4a); K = 1 - L^2/c^2, 1/c^2 = 1/b^2 - 2pi^2/a^2, L^2 = lambda*Lambda/3 + r0^2/4 (5a); lambda = thermal mfp in graphite, Lambda = absorption mfp, r0^2/4 = age of nascent thermal neutrons. In the worked examples the sign is used as k = 1 + L^2(2pi^2/a^2 - 1/b^2)", "", FERMI, fl(542, "Eqs. (3a)-(5a)"),
  "Thus, if L, the migration length, is known, a measurement of the relaxation distance b, associated with the first harmonic of the neutron intensity, will determine the reproduction factor corresponding to a lattice of infinite dimensions similar to the one being tested.", "medium")
F(T, "How L^2 was obtained", "from the graphite density and the cadmium ratio", "", FERMI, fl(543),
  "The migration length L (Eq. (5a)) can be calculated from the graphite density and the cadmium ratio.", "high")
F(T, "Relaxation distance from two foil positions (Eq. 6a, as printed)", "b = D / ln[(A_ni)2/(A_ni)1], D = distance between the positions (after background, harmonic and end corrections)", "", FERMI, fl(543),
  "Finally, after making the harmonic and end corrections, one calculates b from the relation b = D/ln{(A_ni)2/(A_ni)1}, (6a) where D is the distance between the two positions at which (A_ni) is measured.", "medium")
F(T, "Raw foil data (Appendix I Tables I, III, V)", "net A_ni at x = 4, 6, 10 lattice units: Pile 18 33494, 17291, 4443 (A_cd(6) = 2747); Pile 27 34177, 18067, 4801 (A_cd 2726); Pile 28 36680, 19530, 5212 (A_cd 2865); Pile 29 37320, 20980, 6001 (A_cd 3200)", "counts/min", FERMI, fl(544) + " to p. 545", None, "high")
F(T, "Corrections and fits (Appendix I Tables II, IV)", "harmonic corrections 1.0193/1.0039/1.0002 and end corrections 1.0006/1.0022/1.0323 at x = 4/6/10; least-squares log10 I = 5.11350 - 0.14525x (Pile 18), 5.10980 - 0.14135x (Pile 27)", "", FERMI, fl(544) + " to p. 545", None, "high")
F(T, "Recomputed k values", "k = 1 + L^2(2pi^2/a^2 - 1/b^2) with a = 256.9 cm: 1.0321 (Pile 18), 1.0392 (Pile 27), 1.0709 (Pile 29); b_m recomputed 71.11 cm", "", DER, "cp1_derived_checks.py", None, "high")
F(T, "Purpose of exponential piles", "measure k-infinity of a lattice and find the optimum cell constants without building a critical pile", "", FERMI, fl(542),
  "The exponential pile experiment is designed to determine the reproduction factor k of an infinite lattice of uranium lumps in graphite without the necessity of constructing piles of very large dimensions.", "high")

# ---------------------------------------------------------------- factors / diffusion
T = "Four factors and diffusion constants"
F(T, "Thermal utilization factor f (the only factor quoted)", "0.866 (UO2/Speer), 0.869 (UO2/AGOT), 0.871 (metal/AGOT)", "", FERMI, fl(545, "Appendix I, Table VI"), None, "high")
F(T, "eta, epsilon, p", "not given in Fermi (1952) or in Reed (2015)", "", FERMI, "all 24 PDF pages of Fermi read; Reed text searched", None, "medium")
F(T, "Cadmium ratio in most of the pile", "about 6.6", "", FERMI, fl(541),
  "The cadmium ratio in the greatest fraction of the volume of our structure is about 6.6", "high")
F(T, "Migration area L^2 ('migration length' squared) of the CP-1 lattices", "666-712 cm^2 (L ~ 26-27 cm)", "cm^2", FERMI, fl(545, "Appendix I, Table VI"), None, "high")
F(T, "sigma-pile diffusion theory", "D Delta n - n/t + q = 0 (1b), D = lambda v/3; L^2 Delta n - n = 0 with L^2 = Dt; 1/L^2 = 1/b_lm^2 - pi^2(l^2/a^2 + m^2/b^2) (4b); end correction 1/(1 - exp(-2(Z-z)/b11)) (5b)", "", FERMI, fl(546, "Theory"),
  "...where L is the diffusion length (=Dt).", "high")
F(T, "sigma-pile measurements", "indium foils 26 cm^2, 92.4 mg/cm^2; 54-min half-life; b11 = Z13/ln(I1/I3); combined corrections 1.0056 (slot 1), 1.0131 (slot 3); piles ~5x5x5 ft or 168 x 157 cm x 157 cm high", "", FERMI, fl(546) + " to p. 547",
  "Measurements were made with indium foils of 26 cm^2 area weighing 92.4 mg/cm^-2. ... Assuming a half-life of 54 minutes for indium the initial activity after infinite irradiation was calculated.", "high")
F(T, "Split of L^2 into Fermi age and thermal diffusion area", "with L_th^2 ~ (1-f) L_C^2 (L_C from Table VII): tau ~ 340-375 cm^2 (sqrt(tau) ~ 18-19 cm), L_th^2 ~ 330 cm^2", "cm^2", DER,
  "cp1_derived_checks.py (homogenized-cell approximation; not stated by Fermi)", None, "low")

# ---------------------------------------------------------------- approach to criticality
T = "Approach to criticality"
F(T, "Main-text Table I 'Measurements on the pile during construction'", "layer: A (cpm), R_eff (cm), R_eff^2/A -- 15: 42, 128, 390; 19: 78, 158, 320; 23: 119, 187, 294; 25: 148, 200, 270; 29: 221, 225, 229; 33: 345, 248, 178; 36: 470, 265, 149; 41: 350 [sic], 288, 98; 45: 1360, 308, 70; 47: 1940, 317, 52; 51: 4400, 332, 25; 54: 12400, 344, 9.5; 57: divergent, 356, --", "", FERMI,
  fl(537, "main-text Table I") + "; CSV: fermi1952_table1_approach.csv", None, "high")
F(T, "Table I misprint at layer 41", "A printed 350 but R_eff^2/A = 98 with R_eff = 288 cm needs A ~ 846 (probably 850)", "", DER, "cp1_derived_checks.py", None, "high")
F(T, "Principle of the method", "for k = 1 the central foil activity A from natural neutrons grows as R^2, so R_eff^2/A falls to zero at the critical size", "", FERMI, fl(538),
  "In a spherical structure having the reproduction factor 1 for infinite dimensions the activation of a detector placed at the center due to the natural neutrons is proportional to the square of the radius.", "high")
F(T, "Neutron source during construction", "only spontaneous-fission neutrons from the uranium", "", FERMI, fl(537),
  "For these measurements the natural neutrons spontaneously emitted by uranium are a perfectly adequate source and no other source of neutrons was added.", "high")
F(T, "Detectors during construction", "BF3 counter in a slot ~43 in above the floor; indium foil irradiated nightly near the center; (App. II) 2 1/2 x 2 1/2-in slot in the 11th layer to beyond the center with a BF3 proportional counter in a 2x2x12-in graphite block", "", FERMI, fl(537) + "; p. 551",
  "A BF3 counter was inserted in a slot about 43 inches from the ground and its readings were taken at frequent intervals of time.", "high")
F(T, "Appendix II Fig. 6 counting rate vs completed layer (digitized)", "(layer, cpm) ~ (15, 60), (19, 95), (23, 127), (25, 146), (29, 209), (33, 267), (36, 328), (40, 429), (41, 475), (45, 653), (47, 807), (51, 1658), (53, 4318); vertical line at layer ~56.6", "counts/min", FERMI,
  fl(551, "Appendix II, Fig. 6 'Intensity of reaction during construction'") + "; digitized by digitize_fermi_fig6.py -> fermi1952_fig6_digitized.csv (+/-0.3 layer, +/-15 cpm)", None, "medium")
F(T, "Fig. 2", "R_eff^2/A vs layer; the critical layer is where the curve meets the x axis", "", FERMI, fl(538, "Fig. 2 'Plot showing the approach to the critical size during construction'"),
  "The values of R_eff^2/A are plotted in Fig. 2. The critical layer is at the intersection of the curve with the x axis.", "high")
F(T, "Independent extrapolations of Table I", "straight line through layers 51-54 -> 55.8; through 45-54 -> 55.1; fit of R_eff^2/A vs R_eff^2 (layers 29-54, excluding 41) -> R_c ~ 344 cm (layer ~54)", "", DER, "cp1_derived_checks.py", None, "medium")
F(T, "Cadmium precaution during stacking", "cadmium strips inserted well before the critical layer and withdrawn once a day to check the approach", "", FERMI, fl(538),
  "During the construction as a matter of precaution, appreciably before reaching this critical layer, some cadmium strips were inserted in suitable slots. They were removed once every day with the proper precautions in order to check the approach to the critical conditions.", "high")

# ---------------------------------------------------------------- control, kinetics, power
T = "Control and kinetics"
F(T, "Shutdown worth of one cadmium strip", "any single strip makes the pile subcritical", "", FERMI, fl(538),
  "It was actually found that any one of the cadmium strips is alone sufficient to bring the pile below the critical conditions.", "high")
F(T, "Rod complement", "manual cadmium strips + two weight-driven safety rods (magnet catch) + one motor-driven automatic control rod", "", FERMI, fl(538),
  "Besides a number of cadmium strips that can be used for manual operation of the pile, the pile is provided also with two safety rods and one automatic control rod.", "high")
F(T, "Period with all cadmium out", "intensity doubles about every minute (relaxation time ~2 min)", "", FERMI, fl(539, "Operation of the Pile"),
  "Indeed, for our pile, when all the cadmium is completely outside of the pile, the intensity rises approximately at the rate of a factor of 2 every minute. ... Since in these conditions, the relaxation time is about two minutes, ...", "high")
F(T, "Relaxation time near critical", "230 min / x (x = rod distance from critical position in cm) for one strip; 180 min / x for the automatic rod; attributed to delayed neutrons", "", FERMI, fl(539),
  "It has been found, for example, that for one of our controlling strips, the relaxation time is given by: 230 minutes/x, where x is the distance of the rod from the critical position expressed in cm. ... For the automatic control rod the corresponding constant is 180 minutes. These long relaxation times which are due to the existence of a small percentage of delayed neutrons emitted in the fission process ...", "high")
F(T, "Rod hardware", "safety rod: 1/8-in cadmium sheathed in steel, pulled in by a 100-lb weight in ~2 s; regulating rod: 15 ft overall, 11 ft 9 in of travel, boron-steel sandwich (center piece 1.5 wt% boron), ~20 s to insert; position settable to 0.05 in", "", FERMI, fl(553) + " to p. 556, Figs. 8-10",
  "The safety rods go in in about 2 seconds while the regulating rod requires 20 seconds.", "high")
F(T, "SCRAM line", "three automatic safety circuits from separate BF3 chambers on a common 'SCRAM' line", "", FERMI, fl(556),
  "These relays are actuated through a common \"SCRAM\" line. If this line is opened at any point, all rods go in.", "high")

T = "Operation and power"
F(T, "Power at first operation (Dec 2, 1942)", "about 1/2", "W", FERMI, fl(540),
  "The intensity was permitted to increase up to a value corresponding to an energy production of about 1/2 watt.", "high")
F(T, "High-intensity test", "~200 W on December 12, 1942, for ~45 min", "W", FERMI, fl(540),
  "A higher intensity test was made on December 12 when the pile was operated to an energy production of approximately 200 watts.", "high")
F(T, "Neutrons per fission assumed by Fermi", "2.2", "", FERMI, fl(541),
  "If we assume that 2.2 neutrons per fission are emitted, we obtain from this the number of fissions per second expressed by the formula F=7200 A0.", "high")
F(T, "Energy per fission and power calibration", "200 MeV = 3.2e-4 erg; P = 2.3e-7 x A0 W (A0 = central indium-foil activity, cpm); q = 0.00156 A_Res; mean activity ~0.3 A0; total neutrons 1.6e4 A0 per s", "", FERMI, fl(541),
  "Assuming that the energy produced per fission is 200 Mev, equivalent to 3.2x10^-4 erg, the power output of the pile is given by 2.3 A0 erg/sec = 2.3x10^-7xA0 watts.", "high")
F(T, "Radiation survey at ~200 W (main-text Table II)", "near pile 50 mR/min; pile room far from pile 6; corridors 2; tower room 0.0005; Ellis St sidewalk nearest 0.05, farthest 0.01; control 0.001", "mR/min", FERMI, fl(540, "main-text Table II"), None, "high")

# ---------------------------------------------------------------- 5. rationale
T = "Lattice design rationale"
F(T, "How the cell constants were chosen", "empirically: optimum cell constants (spacing and lump size) found with exponential piles for pressed UO2 (6.1 g/cc) and cast metal (18 g/cc)", "", FERMI, fl(542),
  "From such pile experiments the optimum cell constants have been determined for pressed UO2 (density=6.1 g/cm3) and cast uranium metal (density=18 g/cm3), together with the values of k associated with these optimum lattices in graphite of poorer quality than that available for the chain-reacting pile.", "high")
F(T, "Metal lumps deliberately undersize", "6-lb lumps used; 7-8 lb would have given higher k but a smaller metal-bearing volume", "", FERMI, fl(537),
  "Since the amount of metal available was only about 6 tons, the metal-bearing part of the lattice was designed for best utilization of the metal rather than for best reproduction factor. ... The use of heavier metal lumps of seven or eight pounds would have given a better reproduction factor. Since, however, heavier metal lumps would have reduced the volume of the metal-bearing part of the lattice, it was deemed advisable to use lumps somewhat undersize.", "high")
F(T, "Grading of materials", "approximately spherical pile with best materials at the center and quality decreasing outward in shells", "", FERMI, fl(549),
  "...that of highest quality was placed at the center with the less reactive types arranged in concentric shells; the quality decreasing outward from the center.", "high")
F(T, "Reed's explanation of the 8.25-in spacing", "thermalization random walk sqrt(N) lambda_s ~ 19 cm, close to the 21-cm pitch", "", REED, rl(101, "Sect. 3.2") + "; p. 104",
  "In this section we quantify the meaning of \"thermal,\" and estimate the typical distance a neutron will travel during the thermalization process; this will give us insight as to why the lumps of uranium in CP-1 were distributed as a cubical lattice with a spacing of 8.25 in. (21 cm).", "high")
F(T, "Lumping vs homogeneous mixture", "not discussed explicitly in Fermi (1952) or Reed (2015); the course slide notes that moderation 'helps skip capture resonances in U-238'", "", SL, "Materials/reactor2.pdf, slide 5",
  "Moderation a) thermalizes b) helps skip capture resonances in U-238", "medium")
F(T, "U-238 resonance forest", "below ~0.01 MeV, 238U capture resonances reach thousands of barns", "", REED, rl(32, "Sect. 1.9"),
  "To aggravate the situation further, the capture cross-section of 238U below about 0.01 MeV is characterized by a dense forest of capture resonances with cross-sections of up to thousands of barns", "high")

# ---------------------------------------------------------------- 6. Reed
T = "Reed moderation estimate"
F(T, "Head-on collision with carbon", "v = (m_n - m_C)/(m_n + m_C) v0 ~ (11/13) v0 per collision (Eqs. 3.12-3.13)", "", REED, rl(102) + " to p. 103, Eqs. (3.12)-(3.13)",
  "A carbon atom is about 12 times as massive as a neutron, so v ~ (11/13) vo.", "high")
F(T, "Collisions to thermalize (head-on)", "N ~ 54 from E/E0 = (11/13)^(2N), E0 = 2 MeV, E = 0.0253 eV (Eq. 3.15)", "", REED, rl(103, "Sect. 3.2, Eq. (3.15)"),
  "For Eo = 2 MeV and E = 0.0253 eV, N ~ 54, not a very large number. In reality we should expect to need a somewhat larger number of collisions to achieve thermalization as not all of them will be head-on as assumed here, but even a factor of two increase in N would not change our final conclusion drastically.", "high")
F(T, "Scattering mean free path in graphite", "lambda_s = 1/(sigma_s n) ~ 2.6 cm (~1 in), with rho = 1.62 g/cm^3, n ~ 8.13e28 m^-3, sigma_s(12C, thermal) = 4.746 b from KAERI (Eqs. 3.16-3.17)", "cm", REED, rl(103, "Eqs. (3.16)-(3.17)"),
  "The density of graphite is 1.62 g/cm3, for which n ~ 8.13 x 10^28 m^-3. For thermal neutrons, the elastic scattering cross-section for 12C is 4.746 bn; this number is taken from the KAERI site referenced in Appendix B. These figures give lambda_s ~ 2.6 cm. This is equivalent to about 1 in.", "high")
F(T, "Thermalization displacement", "sqrt(N) lambda_s ~ sqrt(54) (2.6 cm) ~ 19 cm; N = 100 -> ~26 cm", "cm", REED, rl(104, "Sect. 3.2"),
  "...the resulting average displacement from the starting point will be sqrt(N) lambda. In the present case the neutron displacement will be sqrt(N) lambda_s ~ sqrt(54)(2.6 cm) ~ 19 cm, a figure very close to CP-1's 21-cm lattice spacing. For N = 100, we would have a mean displacement of only about 26 cm.", "high")
F(T, "Reed's conclusion", "CP-1 sized for minimum volume with effective thermalization", "", REED, rl(104),
  "Fermi designed CP-1 to occupy the minimum volume possible while achieving effective neutron thermalization.", "high")
F(T, "Assumptions of the estimate", "head-on (maximum-loss) elastic collisions with stationary 12C; non-relativistic kinematics; the thermal sigma_s = 4.746 b used at all energies; equal-length isotropic random steps (no transport correction); infinite medium", "", REED, rl(102) + " to p. 104",
  "Strictly, this applies only for neutrons scattering through a medium of infinite extent, but since any sensible reactor will have a size considerably greater than lambda_s, this is not a problem.", "medium")
F(T, "Scatterings to thermalize (restated)", "on the order of 50", "", REED, rl(124, "Sect. 4.1"),
  "We saw in Sect. 3.2 that on the order of 50 or so scatterings are required to thermalize a neutron of initial energy 2 MeV.", "high")
F(T, "Logarithmic energy decrement xi", "not given by Reed; his xi is Peierls' criticality parameter xi^2 = sigma_f(nu-1)/(sigma_el + nu sigma_f)", "", REED, rl(87, "Sect. 2.6, Eq. (2.87)"), None, "medium")
F(T, "Standard xi for carbon and collision count", "alpha = (11/13)^2 = 0.716; xi = 1 + alpha ln(alpha)/(1 - alpha) = 0.158; N(2 MeV -> 0.0253 eV) = 115; N(2 MeV -> 500 eV) = 53; sqrt(115) x 2.6 cm ~ 28 cm", "", DER,
  "course_xs_checks.py (textbook isotropic-CM elastic-scattering formula)", None, "high")
F(T, "Maximum fractional energy loss per collision", "4A/(1+A)^2 = 0.284 for carbon (E'/E >= 0.716)", "", SL, "Materials/reactor2.pdf slides 5 and 9; fermisubroutines.f ELOSS",
  "Why H? recall maximum recoil energy =4Mm/(M+m)^2", "high")

T = "Reed thermal-neutron definitions"
F(T, "Most probable speed and energy at 298 K", "v_mp = sqrt(2kT/m) = 2217 m/s; E = m v_mp^2/2 = 4.115e-21 J = 0.025 eV (Eqs. 3.9-3.11)", "", REED, rl(102, "Eqs. (3.9)-(3.11)"),
  "Thermalization is taken to correspond to T = 298 K (about 77 F), that is, approximately room temperature.", "high")
F(T, "Conventional thermal neutron", "v = 2200 m/s, E = 0.0253 eV (vs ~2 MeV at birth)", "", REED, rl(102),
  "More precisely, \"thermal\" neutrons are defined in technical nuclear physics literature to have v = 2,200 m/s, which corresponds to an energy of 0.0253 eV. This value is much less than the typical ~2 MeV with which secondary neutrons emerge from a fissioned nucleus.", "high")
F(T, "Energy-temperature conversion", "T ~ 11,600 x KE[eV]", "K", REED, rl(102),
  "...then the equivalent temperature in Kelvin is given approximately by T ~ 11,600 (KE).", "high")
F(T, "Reference energy of 'slow' cross sections", "0.0253 eV", "eV", REED, rl(98, "Sect. 3.1"),
  "For the latter, the cross-sections refer to neutrons of kinetic energy 0.0253 eV; the origin of this number is explained in Sect. 3.2.", "high")

T = "Reed reproduction factor"
F(T, "General formula (Eqs. 3.3-3.4)", "k = [F nu5 sigma_f5 + (1-F) nu8 sigma_f8] / sigma_total, sigma_total = F(sigma_f5 + sigma_c5) + (1-F)(sigma_f8 + sigma_c8); F = 0.0072 for natural U", "", REED, rl(100, "Eq. (3.4)") + "; Eq. (3.3) on p. 99",
  "In natural uranium, F = 0.0072; we ignore here the very small natural abundance of 234U.", "high")
F(T, "k_fast for natural uranium", "0.283 (sigma_total = 2.958 b)", "", REED, rl(100, "Eqs. (3.5)-(3.6)"),
  "Since kfast < 1, a self-sustaining chain reaction using unmoderated neutrons with natural uranium is impossible.", "high")
F(T, "k_slow for natural uranium", "1.337 = (0.0072)(2.421)(584.4)/7.617 (sigma_total = 7.617 b)", "", REED, rl(100, "Eqs. (3.7)-(3.8)"),
  "Since k > 1, a self-sustaining reaction with moderated neutrons and natural uranium is possible. This slow-neutron reproduction factor is the premise underlying CP-1 and all commercial power-producing reactors.", "high")
F(T, "What k_slow represents", "Reed's k_slow ignores moderator absorption, resonance capture, leakage and fast fission, so it is the thermal eta of natural U; Fermi's measured lattice k-infinity is only 1.03-1.07", "", DER,
  "comparison of Reed Eq. (3.8) with Fermi Appendix I Table VI", None, "medium")
F(T, "k_fast vs enrichment", "k_fast > 1 only for F ~ 0.53 or more; F = 0.90 gives 2.02", "", REED, rl(100, "Fig. 3.2"),
  "Figure 3.2 shows kfast as a function of F; kfast does not exceed unity until F ~ 0.53.", "high")
F(T, "Neutrons released per U-235 fission", "some 2.4", "", REED, rl(97, "Sect. 3.1"),
  "...for each neutron consumed in fissioning a 235U nucleus some 2.4 are on average released...", "high")
F(T, "Reproduction factor for 3%-enriched fuel (Eq. 3.21)", "1.835 for F = 0.03 and nu = 2.421; US power reactors use F ~ 0.03", "", REED, rl(106, "Sect. 3.3, Eq. (3.21)"),
  "In a reactor fueled with uranium enriched to F = 0.03, the present k evaluates to 1.835 for v = 2.421 (Table 3.1). ... For various reasons, power-producing reactors in the United States use fuel enriched to F ~ 0.03.", "high")
F(T, "Non-fission capture in U-235", "about 1 in 7 thermal absorptions", "", REED, rl(98),
  "...upon capturing a slow neutron, a 235U nucleus has about a one-in-seven chance of not fissioning.", "high")

T = "Reed cross sections"
F(T, "Table 3.1 fissility parameters (fast / slow)", "sigma_f5 1.235 / 584.4 b; sigma_c5 0.08907 / 98.81 b; nu5 2.637 / 2.421; sigma_f8 0.3084 / 0 b; sigma_c8 2.661 / 2.717 b; nu8 2.655 / 2.448", "b", REED, rl(99, "Table 3.1"), None, "high")
F(T, "U-238 fast 'capture' includes inelastic scattering", "2.661 b = 0.0664 b true capture + 2.595 b inelastic", "b", REED, rl(98),
  "The number given in Table 3.1 for the capture cross-section of 238U for fast neutrons, 2.661 bn, is the sum of this isotope's true capture cross-section for fast neutrons (0.0664 bn) plus its inelastic scattering cross-section for fast neutrons (2.595 bn).", "high")
F(T, "Appendix B thermal (0.0253 eV), U-235", "rho 18.71 g/cm^3; A 235.04 g/mol; sigma_capture 98.81 b; sigma_fission 584.4 b; sigma_elastic 15.04 b; nu 2.421", "", REED, rl(158, "Appendix B, Sect. 6.2.1"), None, "high")
F(T, "Appendix B thermal (0.0253 eV), U-238", "rho 18.95 g/cm^3; A 238.05 g/mol; sigma_capture 2.717 b; sigma_fission 0; sigma_elastic 9.360 b; nu 2.448", "", REED, rl(158, "Appendix B, Sect. 6.2.1"), None, "high")
F(T, "Appendix B fast (2 MeV), U-235", "sigma_capture 0.089 b; sigma_fission 1.235 b; sigma_elastic 4.566 b; nu 2.637; spontaneous-fission half-life 1.0e19 y", "", REED, rl(158, "Appendix B, Sect. 6.2.2"), None, "high")
F(T, "Appendix B fast (2 MeV), U-238", "sigma_capture 0.066 b; sigma_fission 0.308 b; sigma_elastic 4.804 b; nu 2.655; spontaneous-fission half-life 8.2e15 y", "", REED, rl(158, "Appendix B, Sect. 6.2.2"), None, "high")
F(T, "Appendix B, Pu-239 and Pu-240", "thermal Pu-239: rho 15.6, sigma_c 270.3, sigma_f 747.4, sigma_el 7.968 b, nu 2.872; Pu-240: sigma_c 289.4, sigma_f 0.059, sigma_el 1.642 b, nu ~3. Fast Pu-239: 0.053, 1.800, 4.394 b, nu 3.172; Pu-240: 0.093, 1.357, 4.319 b, nu 2.257", "", REED, rl(158, "Appendix B"), None, "high")
F(T, "Appendix B notes", "fast values are fission-spectrum averages (table heading '2 MeV'); nu(U-238, fast) is for 2.9 MeV; cross sections from the KAERI Table of Nuclides, nu from ENDF; rho(U-235) = (235/238) x 18.95", "", REED, rl(158) + " to p. 159",
  "For fast neutrons, cross-sections represent averaged values over the fission-energy spectrum. Secondary neutron numbers are adopted from ENDF files.", "high")
F(T, "Carbon-12 thermal cross sections (Table 4.1)", "sigma_total 4.750 b; sigma_elastic 4.746 b; sigma_radiative-capture 0.003530 b; sigma(n,alpha) 0.07265 b [as printed]; 'adopted' capture 0.076180 b", "b", REED, rl(122, "Sect. 4.1, Table 4.1"),
  "These cross-sections are for thermal neutrons and are adopted from the KAERI site listed in Appendix B.", "high")
F(T, "Boron cross sections (Table 4.1)", "10B: total 3840 b, (n,alpha) 3837 b, elastic 2.144 b, radiative capture 0.500 b; 11B: total 5.050 b, elastic 5.045 b, adopted capture 0.036455 b; natural 10B:11B = 19.9:80.1%", "b", REED, rl(122, "Table 4.1"), None, "high")
F(T, "Carbon at 2 MeV", "not tabulated by Reed (Appendix B covers only U and Pu)", "", REED, rl(158, "Appendix B"), None, "high")
F(T, "Graphite purity requirement", "for a total capture cross section of 0.1 b: graphite >99.996% pure, at most 1 boron atom in 32,000; Hanford graphite held to 0.4 ppm boron", "", REED, rl(123, "Sect. 4.1"),
  "This means that the graphite must be >99.996 % pure to keep the neutron-capture cross-section to the modest figure of 0.1 barns. Put another way, the total boron number fraction cannot exceed 0.0000312, that is, no more than one atom in 32,000 in the graphite can be boron! According to a U.S. Department of energy history of the Hanford reactors, boron in the graphite blocks in those reactors was held to a level of 0.4 ppm (DOE 2001).", "high")
F(T, "Survival through thermalization", "P(survive 50 scatterings, sigma_cap = 0.1 b) ~ 0.779; 0.632 for 0.12 b; 0.526 for 70 scatterings", "", REED, rl(124, "Eq. (4.10)"), None, "high")
F(T, "Mean free path definition", "<x> -> 1/(sigma n) when sigma n L is large (Eq. 2.14); example lambda_f(U-235, fast) = 16.9 cm", "", REED, rl(54, "Sect. 2.1, Eq. (2.14)") + "; p. 55",
  "This quantity is known as the characteristic length or mean free path for the particular reaction quantified by sigma.", "high")
F(T, "Fission energy and plant efficiency", "E_f ~ 180 MeV; thermal efficiency 0.3-0.4", "", REED, rl(104, "Sect. 3.3, Eq. (3.18)"),
  "If Ef is given in MeV (Ef ~ 180 MeV), then the reaction rate necessary to sustain thermal power production Pt in MW is", "high")

T = "Reed Hanford comparison"
F(T, "Hanford production-pile lattice", "graphite core 36 ft wide x 36 ft tall x 28 ft deep; ~75,000 bricks ~4 in square x 4 ft; one in five bored; fuel tubes ~8 in apart; 2,004 tubes; ~250 t natural-U slugs ~9 in long x 1.4 in diameter", "", REED, rl(105, "Fig. 3.3 caption"),
  "Each pile comprised some 75,000 graphite bricks about 4 in. square by 4 ft long, with one in every five bored lengthwise to accommodate fueling tubes spaced about 8 in. apart.", "high")

# ---------------------------------------------------------------- course
T = "Course materials"
F(T, "HW5 slab-study parameters", "graphite slab 1 cm < D < 50 cm; 'useful' neutrons below ~500 eV; u235fission.in arrays of at least 32,000 elements (E in MeV, sigma_f in b)", "", HW, "Project5.pdf (PHYS250 Homework #5), p. 1",
  "Plot those as a function of D, for 1 cm < D < 50 cm.", "high")
F(T, "'Unleashing the Claude' task", "CP-1 geometry (U spheres in a cubic graphite lattice, periodic/toroidal cell), then long fuel rods in water (LWR)", "", HW, "Project5.pdf p. 1",
  "Reuse the subroutines but change the geometry to that actually used in CP-1 (spheres of Uranium in a cubic lattice, surrounded by graphite). You may want to use a toroidal lattice for this (what goes out one side of the cube comes in the opposite). How much closer is your prediction to the value of D that was used in the day? Examine then the geometry of long fuel rods inserted in water, as in a commercial power reactor (search for their typical dimensions). What is optimal D then, and why is it different? How does it compare with the actual fuel rod spacing in a light water reactor?", "high")
F(T, "Course carbon cross-section model (XSECT)", "sigma_el = 5 b below 10 keV, 10.5 - 1.346 log10(E/eV) b above (2.42 b at 1 MeV, 2.02 b at 2 MeV); sigma_abs = 6.442e-4 E^-0.49421 b below 1 keV (3.96 mb at 0.0253 eV), 1.5e-5 b (1-100 keV), 2e-5 b (0.1-5 MeV), 4e-6 exp(3.2189e-7 E) b above 5 MeV", "b", SUB,
  "Materials/fermisubroutines.f, SUBROUTINE XSECT (evaluated with course_xs_checks.py)", "CHECK THESE APPROXIMATIONS VS THE PLOTS IN THE HANDOUTS", "high")
F(T, "Course thermal cutoff and scattering law (ELOSS)", "energies below 0.1 eV are set to 0.02 eV and scatter isotropically; otherwise recoil energy uniform on [0, 4A/(1+A)^2 E]", "", SUB, "fermisubroutines.f, SUBROUTINE ELOSS",
  "ROUND UP ANY ENERGY BELOW 0.1 EV TO 0.02 EV (THERMAL)", "high")
F(T, "Course fission spectrum (ENERGY)", "P(E) ~ sqrt(E) exp(-E/1.4 MeV) for E < 9.999 MeV, sampled by rejection (mean ~2.1 MeV)", "", SUB, "fermisubroutines.f, SUBROUTINE ENERGY", "APPLY MAXWELL SPECTRUM", "high")
F(T, "Course U-235 fission table", "31,882 rows, 1e-11 to 20 MeV; sigma_f(0.0253 eV) = 585 b, 1.27 b at 2 MeV (log-log interpolation)", "b", U235, "u235fission.in (evaluated with course_xs_checks.py)", None, "high")
F(T, "Lecture-slide numbers", "Szilard to Fermi (1939): '50 tons of graphite and 5 tons of U'; ~40 us to thermalize and fission in a reactor; ~4% enrichment best for LWRs; '2000F, 1000psig, 50kW/l'; mean free path for thermal fission ~4 cm in natural U and <1 cm at 4% enrichment", "", SL, "Materials/reactor2.pdf slides 1-2, 5, 8 (slide 8 handwritten)",
  "1939: Szilard to Fermi: why don't we get ourselves 50 tons of graphite and 5 tons of U? (1942: Chicago pile).", "medium")
F(T, "Reaction-rate figure of merit", "R = K Phi sigma = K Int Phi(E) sigma(E) dE, hence R ~ sigma v", "", SL, "Materials/reactor2.pdf slide 10 (handwritten)", None, "medium")

# ---------------------------------------------------------------- inconsistencies
T = "Printed inconsistencies"
F(T, "Metal-lattice Laplacian", "101.7e-6 cm^-2 (p. 537) vs 101.2e-6 (Appendix I Table VI, p. 545) vs +102 (main-text Table III, p. 540)", "cm^-2", FERMI, "Fermi pp. 537, 540, 545", None, "high")
F(T, "Pile 18 L^2", "text prints 'L^2 = 7.2 cm^2'; Table VI gives 712 cm^2, which reproduces k = 1.032", "cm^2", FERMI, fl(544), "For this pile L^2=7.2 cm^2.", "high")
F(T, "Regulating-rod boron content", "text: center piece 1.5 wt% boron (p. 554); Fig. 10 label reads '1/4\" 15 % Boron Steel in 4' Lengths' (p. 555)", "", FERMI, "Fermi pp. 554-555",
  "center piece contained 1.5 percent of boron by weight.", "medium")
F(T, "Table III row label", "printed 'AGOT Brown AGOT', evidently the 'AGOT Br+AGOT' cell type of p. 550", "", FERMI, fl(540, "main-text Table III"), None, "medium")

# ---------------------------------------------------------------- tables for md / csv
TABLE1 = [(15, "42", 128, "390"), (19, "78", 158, "320"), (23, "119", 187, "294"), (25, "148", 200, "270"),
          (29, "221", 225, "229"), (33, "345", 248, "178"), (36, "470", 265, "149"), (41, "350 (sic; ~850)", 288, "98"),
          (45, "1360", 308, "70"), (47, "1940", 317, "52"), (51, "4400", 332, "25"), (54, "12400", 344, "9.5"),
          (57, "divergent", 356, "")]
with open(os.path.join(OUT, "fermi1952_table1_approach.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    fh.write("# Fermi, Am. J. Phys. 20, 536 (1952), main-text Table I (p. 537): measurements on the pile during construction\n")
    fh.write("# A = central indium-foil activity (counts/min) from natural neutrons; layer-41 A printed 350 is a misprint (R_eff^2/A=98 needs ~846)\n")
    w.writerow(["layer", "A_cpm_printed", "R_eff_cm", "R_eff2_over_A_printed"])
    for row in TABLE1:
        w.writerow([row[0], row[1].split(" ")[0], row[2], row[3]])

summary = (
    "CP-1 (Fermi, Am. J. Phys. 20, 536 (1952); all 24 PDF pages read) was a cubic lattice of uranium lumps in graphite with an 8.25-in "
    "(20.955 cm; 'about 21-cm') cell side everywhere except a small fraction near the surface. Graphite bricks were 4 1/8 x 4 1/8 x 16 1/2 in, "
    "stacked in 4 1/8-in layers with lumps only in every other layer (a dead-graphite layer between lump-bearing layers). The as-built pile held "
    "771,000 lb (385.5 short tons) of graphite (AGOT 1.62 g/cc, Speer 1.54 g/cc; sigma_a 4.8-6.7 mb) and 19,480 lumps weighing 92,990 lb "
    "(46.5 tons): 2060 cast-metal cylinders 2 1/4 in diameter, 6.0 lb, 18 g/cc; 14,840 UO2 '3 1/4-in pseudospheres' (3 1/4-in cylinders "
    "with 45-deg chamfered edges), 4.72 lb = 2141 g, 6.10 g/cc; plus U3O8 pseudospheres and 3-in cylinders. Metal and the best AGOT were near "
    "the center. Built to 57 layers (critical at about the 56th) as a flattened ellipsoid of 309-cm polar and 388-cm equatorial radius "
    "(R_eff = 355 cm), on a wooden frame inside a balloon-cloth tent, it had k_eff ~ 1.0006 with all cadmium out. Exponential piles gave "
    "k-infinity = 1.067 (metal, nabla^2 = 101.7e-6 cm^-2) and 1.039 (UO2/AGOT, 59e-6), 1.032 (UO2/Speer), with migration area L^2 = 666-712 "
    "cm^2, thermal utilization 0.866-0.871, using k - 1 = L^2 nabla^2. The critical size implies nabla^2 = 78.3e-6 and a mean k of 1.054, "
    "against 73.4e-6 from importance-weighted exponential data, so the exponential k values were ~0.003-0.004 low. The spacing came from "
    "empirical optimization in exponential piles; metal lumps were deliberately undersized (6 lb, not 7-8 lb) to stretch 6 tons of metal. "
    "Reed (3rd ed.) estimates the moderation distance as sqrt(54) x 2.6 cm ~ 19 cm (head-on collisions; lambda_s from 4.746 b and 1.62 g/cc, "
    "pp. 103-104), defines thermal as 2200 m/s = 0.0253 eV (p. 102), and gives k_slow = 1.337 and k_fast = 0.283 for natural U (Eqs. 3.6, 3.8, "
    "p. 100) plus the Appendix B cross sections (p. 158). Neither reading gives eta, epsilon, p, the logarithmic decrement xi, or an explicit "
    "lumped-vs-homogeneous argument. The standard xi = 0.158 gives ~115 collisions and ~28 cm. Printed misprints are flagged (Table I layer 41; "
    "L^2 = '7.2'; dead-graphite shell '1 in.')."
)

bibtex = r"""@article{Fermi1952,
  author  = {Fermi, Enrico},
  title   = {Experimental Production of a Divergent Chain Reaction},
  journal = {American Journal of Physics},
  volume  = {20},
  pages   = {536--558},
  year    = {1952},
  month   = dec,
  doi     = {10.1119/1.1933322},
  note    = {Declassified 1942 Metallurgical Laboratory report; Appendix I by H. L. Anderson, A. C. Graves, P. G. Koontz, L. Seren, A. Wattenberg, G. L. Weil and W. H. Zinn; Appendix II by H. Barton et al.}
}
@book{Reed2015,
  author    = {Reed, Bruce Cameron},
  title     = {The Physics of the {M}anhattan {P}roject},
  edition   = {Third},
  publisher = {Springer},
  address   = {Berlin, Heidelberg},
  year      = {2015},
  isbn      = {978-3-662-43532-8},
  doi       = {10.1007/978-3-662-43533-5}
}
@misc{PHYS250HW5,
  title        = {{PHYS250} Homework \#5: neutron moderation in graphite (``Unleashing the Claude'' extension)},
  howpublished = {Course handout, University of Chicago (Project5.pdf)},
  year         = {2026}
}
@misc{PHYS250slides,
  title        = {Practical applications of fission (lecture slides, reactor2.pdf)},
  howpublished = {{PHYS250} course materials, University of Chicago},
  year         = {2026}
}
@misc{PHYS250subroutines,
  title        = {fermisubroutines.f: {ELOSS}, {ENERGY}, {RANDM}, {XSECT} and {EULER} Fortran subroutines; u235fission.in cross-section table},
  howpublished = {{PHYS250} course materials, University of Chicago},
  year         = {2026}
}"""

open_questions = [
    "Metal cylinder length is not stated anywhere in Fermi (1952); ~2.3 in is derived from 6.0 lb, 18 g/cm^3 and 2 1/4-in diameter.",
    "Exactly which layers and radii held the 2060 metal lumps is not given. Only 'best materials as near as possible to the center', the Metal-AGOT pairing with the highest-quality AGOT (T 10, T 11 core) and the 39.2% importance weight are given.",
    "Main-text Table I prints A = 350 at layer 41, but R_eff^2/A = 98 requires A ~ 846. This is treated as a misprint, though the true value cannot be confirmed from the reading.",
    "The planned dead-graphite shell is printed as '1 in.' thick (p. 549). The 13-ft sphere and 12-ft lattice sphere imply ~1 ft. This is unresolved without another source.",
    "Critical layer: p. 538 and Fig. 2 say ~56th layer, while p. 549 says the chain-reacting condition 'was reached at the 57th layer'. My own linear extrapolations of Table I give layer 54-56 depending on the fit.",
    "Fermi's Eq. (3a)-(5a) are printed with 1/c^2 = 1/b^2 - 2pi^2/a^2 and K = 1 - L^2/c^2, but the worked examples use 1/c^2 = 2pi^2/a^2 - 1/b^2 and k = 1 + L^2/c^2. The printed exponent sign in (3a) also looks inconsistent. Use the numerical convention.",
    "eta, epsilon and p for the CP-1 lattices are not given in either reading (only f = 0.866-0.871). Getting them needs another source, e.g. Weinberg & Wigner or a lattice-physics textbook. It has not been verified here.",
    "Neither reading gives Fermi's separate age (slowing-down area) or the thermal diffusion area of the lattice. The split tau ~ 340-375 cm^2 is my own low-confidence estimate.",
    "Carbon cross sections at 2 MeV are not in Reed's Appendix B. The course XSECT model gives sigma_el ~ 2.0 b. This has not been checked against ENDF/B here.",
    "Reed's Table 4.1 lists sigma(n,alpha) = 0.07265 b and an 'adopted' capture of 0.0762 b for 12C at thermal energy. The radiative capture there is 3.53 mb, and Fermi's measured graphite sigma_a is 4.8-6.7 mb including impurities. For carbon absorption in a simulation, the 3.5-5 mb range is the physically relevant one.",
    "Neither reading discusses lumped vs homogeneous mixtures (resonance self-shielding vs thermal utilization) explicitly. A primary source is needed if the report argues why lumps beat a homogeneous mixture.",
    "The brick-level placement of lumps (holes per drilled brick; 22,000 holes vs 19,480 lumps) is not described beyond the cell-type list on p. 550.",
    "Fig. 10 label '15 % Boron Steel' vs text '1.5 percent of boron by weight' (pp. 554-555).",
]

files = [
    os.path.join(OUT, "cp1_facts.json"),
    os.path.join(OUT, "cp1_facts.md"),
    os.path.join(OUT, "fermi1952_table1_approach.csv"),
    os.path.join(OUT, "fermi1952_fig6_digitized.csv"),
    os.path.join(SCRIPTS, "build_cp1_facts.py"),
    os.path.join(SCRIPTS, "cp1_derived_checks.py"),
    os.path.join(SCRIPTS, "course_xs_checks.py"),
    os.path.join(SCRIPTS, "digitize_fermi_fig6.py"),
    os.path.join(SCRIPTS, "fig6_axes_probe.py"),
    os.path.join(SCRIPTS, "fig6_ticks_probe.py"),
    os.path.join(SCRIPTS, "book_grep.py"),
]

result = {"summary": summary, "facts": facts, "bibtex": bibtex, "files_written": files, "open_questions": open_questions}
with open(os.path.join(OUT, "cp1_facts.json"), "w", encoding="utf-8") as fh:
    json.dump(result, fh, indent=1, ensure_ascii=False)

# ---------------------------------------------------------------- markdown
SRC = {
    FERMI: "E. Fermi, 'Experimental Production of a Divergent Chain Reaction', Am. J. Phys. 20, 536-558 (1952), doi:10.1119/1.1933322 "
           "(file Materials/Fermi_on_CP1_details.pdf; journal page = PDF page + 534; PDF p. 1 is the AIP cover sheet).",
    REED: "B. C. Reed, The Physics of the Manhattan Project, 3rd ed. (Springer, 2015), doi:10.1007/978-3-662-43533-5 "
          "(printed page numbers; PDF page = printed page + 18 in Chs. 1-4 and App. B).",
    HW: "PHYS250 Homework #5 handout (Project5.pdf).",
    SL: "PHYS250 lecture slides 'reactor2.pdf' (Materials/).",
    SUB: "Course Fortran subroutines Materials/fermisubroutines.f.",
    U235: "Course data file u235fission.in.",
    DER: "Computed here from the transcribed numbers (scripts in Claude/data/scripts/).",
}

md = []
md.append("# CP-1 facts from the course readings (Fermi 1952; Reed 2015; PHYS250 materials)\n")
md.append("Generated by `Claude/data/scripts/build_cp1_facts.py`; the same content is in `cp1_facts.json`. "
          "Quotes are near-verbatim transcriptions of the scanned Fermi paper (math rendered in plain text). "
          "Fermi's main text and Appendix I each have their own Tables I-III, so tables are labelled 'main-text' or 'Appendix I'.\n")
md.append("## Sources\n")
for k, v in SRC.items():
    md.append(f"- **{k}**: {v}")
md.append("\n## Summary\n")
md.append(summary + "\n")

md.append("## Quick reference (numbers most likely needed for the simulation)\n")
md.append("| Quantity | Value | Source |")
md.append("|---|---|---|")
quick = [
    ("Lattice pitch (cubic)", "8.25 in = 20.955 cm", "Fermi p. 536, 548"),
    ("Layer thickness / lumps", "4 1/8 in; lumps in every other layer", "Fermi p. 537, 550"),
    ("Brick", "4 1/8 x 4 1/8 x 16 1/2 in", "Fermi p. 549"),
    ("UO2 pseudosphere", "3 1/4-in dia x 3 1/4 in, 45-deg chamfers; 2141 g; 6.10 g/cc (r_eq 4.38 cm)", "Fermi p. 549-550 (Table IX)"),
    ("Metal lump", "2 1/4-in dia cylinder; 6.0 lb = 2722 g; 18 g/cc (L ~ 2.3 in derived; r_eq 3.31 cm)", "Fermi p. 550 (Table IX)"),
    ("Graphite density", "AGOT 1.62, Speer 1.54 g/cc (Reed uses 1.62)", "Fermi p. 544; Reed p. 103"),
    ("Graphite sigma_a", "4.79-5.18 mb (AGOT), 5.4-5.6 (Speer), 6.4-6.7 (US/AGX)", "Fermi p. 547 (App. I Table VII)"),
    ("Graphite/U weight per cell", "6.4 (oxide), 5.1 (metal)", "Fermi p. 543-545"),
    ("Pile as built", "57 layers; ellipsoid 309 cm (polar) x 388 cm (equatorial); R_eff 355 cm", "Fermi p. 536, 538, 540"),
    ("Totals", "771,000 lb graphite; 19,480 lumps, 92,990 lb U compounds (12,400 lb metal)", "Fermi p. 549-550"),
    ("k-infinity (exponential piles)", "metal 1.067-1.07; UO2/AGOT 1.039; UO2/Speer 1.032", "Fermi p. 537, 545"),
    ("Migration area L^2", "666-712 cm^2", "Fermi p. 545 (App. I Table VI)"),
    ("k_eff as built", "~1.0006 (all Cd out)", "Fermi p. 538"),
    ("Reed moderation estimate", "N ~ 54, lambda_s ~ 2.6 cm, sqrt(N) lambda_s ~ 19 cm (N=100: 26 cm)", "Reed pp. 103-104"),
    ("Thermal neutron", "2200 m/s, 0.0253 eV (v_mp at 298 K = 2217 m/s)", "Reed p. 102"),
    ("k_slow / k_fast (nat. U)", "1.337 / 0.283", "Reed p. 100, Eqs. 3.6, 3.8"),
]
for q in quick:
    md.append(f"| {q[0]} | {q[1]} | {q[2]} |")

md.append("\n## Transcribed tables\n")
md.append("### Fermi main-text Table I (p. 537): measurements on the pile during construction\n")
md.append("| Layer | A (cpm, In foil) | R_eff (cm) | R_eff^2/A |")
md.append("|---|---|---|---|")
for r in TABLE1:
    md.append(f"| {r[0]} | {r[1]} | {r[2]} | {r[3] if r[3] else '--'} |")
md.append("\nCritical layer ~56 (R_eff^2/A -> 0, Fig. 2, p. 538); built to 57; CSV in `fermi1952_table1_approach.csv`.\n")

md.append("### Fermi Appendix I, Table VI (p. 545): results of measurements upon test (exponential) piles\n")
md.append("| Pile | Form of U | Graphite | Graphite/U | Cd ratio | Thermal utilization | b (cm) | 1e6/c^2 (cm^-2) | L^2 (cm^2) | k |")
md.append("|---|---|---|---|---|---|---|---|---|---|")
md.append("| 18 | UO2 | Speer | 6.4 | 6.32 | 0.866 | 62.74 | 45 | 712 | 1.032 |")
md.append("| 27 | UO2 | AGOT | 6.4 | 6.67 | 0.869 | 64.52 | 58.9 | 666 | 1.039 |")
md.append("| 29 | Metal | AGOT (lots 10, 11) | 5.1 | 6.56 | 0.871 | 71.10 | 101.2 | 700 | 1.07 |")
md.append("\nEffective side a = 256.9 cm; k = 1 + L^2 (2 pi^2/a^2 - 1/b^2). Main text quotes metal 1.067 / 101.7e-6 and oxide 1.039 / 59e-6 (p. 537).\n")

md.append("### Fermi main-text Table III (p. 540): statistical weight of lattices in the pile\n")
md.append("| Lattice | Statistical weight | nabla^2 x 1e6 (exponential exps.) |")
md.append("|---|---|---|")
for r in [("Metal", "39.2%", "+102"), ("AGOT Br + AGOT (printed 'AGOT Brown AGOT')", "53.5", "+59"), ("Speer", "6.6", "+45"),
          ("U. S. live", "0.5", "-10"), ("Dead", "0.2", "-520"), ("Weighted average", "", "73.4 (observed 78.3)")]:
    md.append(f"| {r[0]} | {r[1]} | {r[2]} |")

md.append("\n### Fermi Appendix I, Table VII (p. 547): diffusion lengths and cross sections of graphites\n")
md.append("| Graphite | L (cm) | L_1.6 (cm) | sigma_a (1e-24 cm^2) |")
md.append("|---|---|---|---|")
for r in [("SP 1", "49.53", "48.35", "0.00549"), ("SP 2", "49.77", "47.93", "0.00563"), ("SP 2'", "50.53", "48.63", "0.00541"),
          ("TO 1", "50.32", "50.64", "0.00499"), ("TO 0, 2, 3, 4, 5, 6", "48.95", "49.71", "0.00518"), ("TO 8, 9, 13", "49.74", "50.49", "0.00502"),
          ("T 10", "50.83", "51.40", "0.00484"), ("T 11", "51.16", "51.70", "0.00479"), ("T 12", "49.86", "50.42", "0.00504"),
          ("T 14", "50.14", "50.67", "0.00499"), ("T 15", "49.71", "50.96", "0.00493"), ("AGX", "43.25", "43.79", "0.00668"),
          ("U. S.", "44.57", "44.79", "0.00638")]:
    md.append(f"| {r[0]} | {r[1]} | {r[2]} | {r[3]} |")
md.append("\nsigma_a = 12.8e-24 / L_1.6^2; SP = Speer, TO/T = AGOT lots, GX 2 = AGX.\n")

md.append("### Fermi Appendix I, Table VIII (p. 549): graphite in pile\n")
md.append("| Source | Brand | lb |")
md.append("|---|---|---|")
for r in [("National Carbon Co.", "AGOT", "510,000"), ("Speer Graphite Co.", "", "145,000"), ("U. S. Graphite Co.", "U. S.", "32,000"),
          ("National Carbon Co.", "AGX", "60,000"), ("AGX + Speer (pier only)", "", "24,000"), ("Total", "", "771,000 = 385.5 tons")]:
    md.append(f"| {r[0]} | {r[1]} | {r[2]} |")

md.append("\n### Fermi Appendix I, Table IX (p. 550): uranium in pile\n")
md.append("| Shape | Compound | Weight (lb) | Density (g/cm^3) | Number | Total (lb) |")
md.append("|---|---|---|---|---|---|")
for r in [("2 1/4-in cylinder", "Metal", "6.0", "18", "2060", "12,400"), ("3 1/4-in pseudosphere", "UO2", "4.72", "6.10", "14,840", "70,000"),
          ("3 1/4-in pseudosphere", "U3O8", "3.99", "5.17", "1200", "4790"), ("3-in cylinder", "UO2", "4.56", "6.14", "540", "2460"),
          ("3-in cylinder", "U3O8", "3.97", "5.20", "840", "3340"), ("Total", "", "", "", "19,480", "92,990 = 46.5 tons")]:
    md.append("| " + " | ".join(r) + " |")

md.append("\n### Fermi Appendix II, Fig. 6 (p. 551), digitized: BF3 counting rate vs completed layer\n")
md.append("Approximate (+/-0.3 layer, +/-15 cpm); full precision in `fermi1952_fig6_digitized.csv`.\n")
md.append("| Layer | 14.9 | 19.1 | 22.8 | 24.9 | 28.8 | 32.9 | 35.8 | 39.8 | 40.9 | 44.9 | 46.8 | 50.7 | 52.9 |")
md.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
md.append("| cpm | 60 | 95 | 127 | 146 | 209 | 267 | 328 | 429 | 475 | 653 | 807 | 1658 | 4318 |")

md.append("\n### Reed Table 3.1 (p. 99) and Appendix B (p. 158)\n")
md.append("| Quantity | U-235 thermal | U-238 thermal | U-235 fast (2 MeV) | U-238 fast (2 MeV) |")
md.append("|---|---|---|---|---|")
for r in [("rho (g/cm^3)", "18.71", "18.95", "", ""), ("A (g/mol)", "235.04", "238.05", "", ""),
          ("sigma_capture (b)", "98.81", "2.717", "0.089 (Table 3.1: 0.08907)", "0.066 (Table 3.1 uses 2.661 incl. inelastic)"),
          ("sigma_fission (b)", "584.4", "0", "1.235", "0.308 (0.3084)"),
          ("sigma_elastic (b)", "15.04", "9.360", "4.566", "4.804"), ("nu", "2.421", "2.448", "2.637", "2.655 (at 2.9 MeV)"),
          ("t1/2 SF (y)", "", "", "1.0e19", "8.2e15")]:
    md.append("| " + " | ".join(r) + " |")
md.append("\nCarbon is not in Appendix B. Reed Table 4.1 (p. 122) gives 12C thermal: sigma_total 4.750, sigma_elastic 4.746, "
          "radiative capture 0.003530, (n,alpha) 0.07265 [as printed], adopted capture 0.076180 b. "
          "The course XSECT model gives 5 b elastic and 3.96 mb absorption at 0.0253 eV, and 2.02 b elastic at 2 MeV.\n")

md.append("## All facts by topic\n")
topics = []
for f in facts:
    if f["topic"] not in topics:
        topics.append(f["topic"])
for t in topics:
    md.append(f"### {t}\n")
    for f in facts:
        if f["topic"] != t:
            continue
        unit = f" [{f['unit']}]" if f.get("unit") else ""
        md.append(f"- **{f['quantity']}**: {f['value']}{unit}  ")
        md.append(f"  *Source:* {f['source']} ({f['locator']}); *confidence:* {f['confidence']}  ")
        if f.get("quote"):
            md.append(f"  > \"{f['quote']}\"")
        md.append("")

md.append("## Open questions / items not verifiable from the readings\n")
for q in open_questions:
    md.append(f"- {q}")
md.append("\n## BibTeX\n")
md.append("```bibtex\n" + bibtex + "\n```\n")
md.append("## Files\n")
for p in files:
    md.append(f"- `{p}`")

with open(os.path.join(OUT, "cp1_facts.md"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(md) + "\n")

print(f"wrote {len(facts)} facts; topics: {len(topics)}")
for p in files[:4]:
    print("  ", p, os.path.getsize(p) if os.path.exists(p) else "MISSING")
