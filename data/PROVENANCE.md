# Thermodynamic data

`thermo-subset.inp` contains unmodified records from NASA CEA `data/thermo.inp`,
commit `2f79a647e85737742fb08a127da00d1ea1d069da`:
https://github.com/nasa/cea/blob/2f79a647e85737742fb08a127da00d1ea1d069da/data/thermo.inp

SHA-256 of the full upstream file: `fa7746572952d74e249e818a82a35c113829742fb421a308e167185528884363`.

The associated NASA CEA NOTICE and Apache 2.0 license are included here. Each
record names its original source. Temperature intervals are in kelvin; the
polynomials yield Cp/R, H/(RT), S/R; R is in J/(mol K). Standard pressure is
100000 Pa. The listed NASA gas records and pure condensed phases are used; a molecular
formula supplied by a user does not imply thermodynamic properties of a fuel.
`extract_nasa.py` regenerates the embedded table from the pinned upstream file.
NASA's uppercase two-letter element identifiers in names are mapped to standard
chemical case (for example `HCL` to `HCl`); original records remain unchanged
in the subset. The extractor checks each selected element and phase and rejects
unsupported elements, unsupported charged records and names with commas. The
explicitly selected C/H/O/N/Ar/Cl/Al/Zr/Mg/F/S ion records and electron retain original
NASA coefficients; NASA's `E` field maps to the opposite signed physical integer
charge. The electron is not a chemical element. The ion subset is not exhaustive.

Neutral `He`, `Ne` and singly charged `He+`, `Ne+` are unmodified records from
the same pinned NASA source. Neutral intervals cover 300–20000 K and ionic
intervals 298.15–20000 K; no extrapolation or additional charge states are
implied. These records expand automatic candidate selection.

The same source supplies the gas-phase records `Kr`, `Xe`, `Kr+` and `Xe+`.
Their temperature intervals meet at 1000 and 6000 K. For neutral atoms the
overall range is 300–20000 K, and for singly charged ions it is 298.15–20000 K.
The source masses of neutral Kr and Xe are 83.8 and 131.293 g/mol respectively.
The pinned NASA file has no neutral `Xe2` record. DOS ASTRA's full composition
includes this dimer in the pure Xe and Ar/Xe laboratory comparisons.

Selected sulfur and fluorine gases, condensed phases, and singly charged atomic
ions also come from the same pinned source, including compounds with Na, K, Mg,
Al and Si. The ambiguous duplicate `Na2S(cr)` and `K2S(cr)` records, `FO2`
isomer names containing commas, and the invalid interval for `NH4F(cr)` are
excluded. Individual records keep their NASA temperature intervals; several
polynomial boundaries are not sufficiently continuous for inverse calculations.
Inclusion does not establish physical accuracy or equivalence to ASTRA.

Neutral gas `C2O` is selected from the same pinned source; its NASA record
covers 300–1000 and 1000–6000 K. It appears in a local ASTRA example, but its
inclusion does not establish model equivalence. The NASA `C3O2` record remains
excluded because existing CHO calculations encountered numerical failures.

The default NASA table contains 449 records. For DOS equilibrium jobs with
neutral `DEL=N2`, the NASA fallback also contains the original gas records
`N3` and `N3H` (Gurvich 1989). Ethermo labels the latter `HN3` to match ASTRA.
Both records cover 300–1000 and 1000–6000 K. They are kept separate because
adding N3 to all jobs caused numerical failures in wide-temperature N/H/O
calculations. The SHA-256 of these two raw records in that order, with LF
line endings and a final newline, is
`f78ae68e6c492894fc88f4a940d2b45092ca0c14940b055f14413120fb737e90`.
The original ASTRA.BAS remains preferable when available.

Twelve neutral Na/K/H/O gases and 29 distinct pure condensed phase records are
included from this same pinned source. The extractor checks their composition
and NASA phase codes, and preserves their individual temperature intervals and
coefficients. The upper endpoint of a fit is not a claim that the corresponding
condensed state is physically stable across the entire range. No condensed-phase
volumes, solutions or additional Na/K ionic compounds are implied.

For `MX` with an installed `ASTRA.BAS`, Ethermo also uses phase names,
formulas and temperature limits from the same pinned NASA file (Gurvich,
1991, lines 14432–14444 and 14458–14477). The second interval of `Si(cr)`
covers 298.15–1690 K. Its first interval has reversed limits (300–298.15 K)
and is ignored. The three solid forms `SiO2(a-qz)`, `SiO2(b-qz)` and
`SiO2(b-crt)` cover 300–848, 848–1200 and 1200–1996 K respectively.
At 848 and 1200 K both adjoining forms are solid. At 1690 K for Si and
1996 K for SiO₂ the solid and liquid records overlap, so the phase is
ambiguous. The embedded silica liquid record and the elemental phase table
supply the formulas and atom counts for matching. All thermodynamic properties of these solution components
come from `ASTRA.BAS`. The solid records supply no coefficients or additional
candidates for calculations with the embedded NASA subset.

For silver in `MX`, the pinned file (lines 10982–10991, Cox 1989, p. 228)
identifies `Ag(cr)` at 300–1235.08 K and `Ag(L)` at 1235.08–6000 K. Both
records specify one Ag atom. Ethermo checks the formula and atom counts
and uses the ranges as phase references only. The common endpoint is
ambiguous. Neither record adds coefficients to the embedded NASA subset.

Four more MX phase references use the same pinned file. Each record
specifies one atom. The solid records cover 300 K up to the shared
melting endpoint, and the liquid record extends from there to 6000 K.

| Metal | Solid records | Internal solid joins (K) | Liquid starts (K) | Lines |
| --- | --- | --- | --- | --- |
| Cu | Cu(cr) | — | 1358 | 12026–12035 |
| Fe | Fe(a), Fe(c), Fe(d) | 500, 800, 1042, 1184, 1665 | 1809 | 12180–12210 |
| Mn | Mn(a), Mn(b), Mn(c), Mn(d) | 980, 1361, 1412 | 1519 | 13446–13470 |
| Ni | Ni(cr) | 400, 631, 1200 | 1728 | 13942–13962 |

The adjacent solid records for Fe(a) and Ni(cr) meet at 1042 and
631 K respectively. These joins preserve the solid classification.
The MX check excludes each shared solid/liquid endpoint, including
1809 K where the embedded subset contains only Fe(L). The properties
and limits of the installed BAS records remain in effect. The phase
references add no species to the embedded subset.

For the 35 elements listed in `src/nasa_element_phases.inc`, the generator
`data/extract_nasa.py` checks the same pinned source, one-atom composition,
condensed phase code, interval continuity and order. The table stores
only the element identity and three temperatures in kelvin (lower bound,
melting point and upper bound). In addition to Si, the initial 300–298.15 K
intervals of Ca(a) and Li(cr) are reversed. Those three intervals are
skipped. Their following records all start at 298.15 K. The liquid records
of Cs, Hg and Rb have internal joins which preserve the liquid phase.
The shared melting point is excluded even when the embedded subset
contains a liquid record at that endpoint. The BAS check also requires
an exact elemental match so Co cannot be used for C1O.

For 224 compounds the pinned source supplies phase bounds for MX
independently of the equilibrium catalog. The generator produces
`src/nasa_compound_phases.inc` from 635 valid intervals. It checks the
spelling, element counts and phase codes, then combines contiguous or
overlapping records for each state of matter. Six reversed intervals
(CrN, FeCl3, FeOCl, Fe3O4, NH4F and Ti3O5) and one zero-width interval
(U3O8) are omitted. The phase check excludes the entire intersection of
solid and liquid intervals, including both endpoints. These intersections
span 525–526 K for LiNO3, 2170–2171 K for Mg2SiO4 and 3103–3105 K for SiC.
Each range is used only to identify an MX component in the installed
ASTRA.BAS. No coefficients from these reference records are imported.

The subset includes eight neutral alkali chloride records from NASA. Gaseous
`KCl`, `K2Cl2`, `NaCl` and `Na2Cl2` cover 300–1000 and 1000–6000 K. For
`KCl(cr)` the intervals are 300–500 and 500–1044 K, and `KCl(L)` covers
1044–6000 K. For `NaCl(cr)` the intervals are 300–500 and 500–1074 K, and
`NaCl(L)` covers 1074–6000 K. NASA phase codes 0, 1 and 2 identify the gas,
crystal and liquid records in this group. The pinned source has a `Na3CL3`
gas record, omitted from this subset, and lacks `NaKCl2`. Both omissions
can affect equilibrium amounts in comparisons with ASTRA.

The Ca/Ti/O data cover gas-phase `Ti`, `TiO`, `TiO2`, `Ti+`, `Ti-`, `TiO+`,
`Ca+` and `CaO+` alongside the existing calcium and oxygen records.
Neutral titanium species start at 300 K and the ions at 298.15 K. The
upper bound is 20000 K except for `TiO2`, which ends at 6000 K. The
condensed records cover Ca, CaO, Ti, TiO, TiO2, Ti2O3, Ti3O5 and Ti4O7
as separate solid phases and liquids. In `Ca(a)` and `Ti3O5(a)` the first
interval runs backwards from 300 to 298.15 K. The raw subset preserves
these lines. Only the subsequent valid intervals, starting at 298.15 K,
enter the numerical table. The pinned source lacks the calcium titanates
`CaTiO3` and `Ca3Ti2O7`. In the shipped Ca/Ti/O example, `ASTRA.BAS`
predicts condensed `Ca3Ti2O7` at 2550 and 2600 K. The NASA subset instead
predicts `CaO(cr)` alongside liquid TiO.

NASA records `CaCL`, `CaCL+` and `CaCL2` supply the gases `CaCl`, `CaCl+`
and `CaCl2` through 6000 K. Their lower bounds are 300, 298.15 and 300 K
respectively. The two solid `CaCL2(cr)` fits cover 100–500 and 500–1048 K.
The liquid `CaCL2(L)` covers 1048–6000 K.

The cobalt subset contains `Co`, `Co+`, `Co-`, `Co(a)`, `Co(b)` and `Co(L)`.
The NASA element field `CO` denotes cobalt. The gas identifier `CO` for
carbon monoxide has separate C and O fields. Both original beta cobalt
records (lines 11730–11745 of the pinned input) remain in the subset.
They describe one beta phase below and above the lambda transition.
The numerical table combines their four fits under `Co(b)`, with bounds
700.1, 800, 1394, 1400 and 1768 K. The alpha phase starts at 300 K
and the liquid extends to 6000 K. The source lacks cobalt oxides, so
these records support automatic NASA selection only in oxygen-free
cobalt mixtures.

The neutral gas `C2H5` is the unmodified NASA CEA record named `C2H5`,
with source `Chen,1990` and intervals 300–1000 and 1000–6000 K. Its inclusion
changes the automatic C/H candidate set and may change calculated equilibrium.
It does not establish a kinetic model or validate the NASA fit experimentally.
`C3H8` is not included: its two NASA polynomials fail this solver's existing
strict HP/UV continuity check at 1000 K, so adding it would reject some previously
supported search intervals. The NASA coefficients were not altered.
The optional `py -3.12 tests/nasa_c2h5_cantera.py <ethermo.exe>` comparison
checks TP, HP and UV against Cantera VCS using these same coefficients.

Neutral gases `HNO`, `HNO2`, `N2H2`, `NO3`, `N2O3` and `N2O5` are unmodified
NASA records, each with 300–1000 and 1000–6000 K polynomial intervals.
NASA describes `N2H2` as trans, cis and 1,1 isomers in equilibrium; it is not
an independently resolved individual isomer. `NO3` is the neutral gas, not
the distinct ion `NO3-`. `HNO2` is identified by the source as cis-trans.
The optional `py -3.12 tests/nasa_nho_cantera.py <ethermo.exe>` compares neutral
TP, HP and UV and ionized TP against Cantera VCS using these same records.

Neutral gases `C2H`, `CH3O`, `HCCO`, `HNCO`, `HNC`, `NCO`, and `CH3CN`
are unmodified records from the same pinned source, each with NASA9 intervals
300–1000 and 1000–6000 K. NASA identifies `CH3O` as methoxy and `HCCO` as
ketenyl; `HNC` is a distinct isomer of `HCN`, and both are retained under
their original different identifiers. These entries alter automatic candidate
selection. The optional `py -3.12 tests/nasa_chon_cantera.py <ethermo.exe>`
compares TP, HP, UV and ionized TP with Cantera VCS using the same coefficients;
this comparison is not experimental validation.

Eighteen additional neutral gases are selected from the same pinned NASA source
for Al/Cl/H/O/N/C mixtures: AL2, ALH, ALH2, ALH3, HALO, HALO2, AL(OH)2,
AL(OH)3, ALOCL, ALOCL2, ALHCL, ALH2CL, ALHCL2, ALOHCL, AL(OH)2CL,
ALOHCL2, ALN and ALC. Each record has intervals 300–1000 and 1000–6000 K.
For compatibility with formula inputs the identifiers AL(OH)2, AL(OH)3 and
AL(OH)2CL are displayed as AlO2H2, AlO3H3 and AlO2H2Cl respectively; the
original NASA records are preserved in `thermo-subset.inp`. HAlO (NASA HALO)
and AlOH (NASA ALOH) are distinct records, not interchangeable isomers. Adding
these candidates can change equilibrium; matching ASTRA's species and its
nozzle calculations is not established.

`atomic-mass-subset.inp` preserves the header and metadata of neutral gaseous
single-atom records from the same pinned file. `extract_atomic_masses.py` checks
the full upstream SHA-256, the element composition, charge, phase, duplicate
records and the legacy C/H/O/N values before generating the subset and
`src/atomic_masses.inc`. Values are source atomic molar masses in g/mol, used
only for composition normalization; an available mass does not supply a
species thermodynamic model. Hydrogen isotope D is not treated as an element.
For radioactive elements, e.g. Rn and U, these are the source's reference values,
not a claim about a sample's isotope composition or a universal standard weight.
To reproduce the 53 NASA entries, run
`python data/extract_atomic_masses.py <pinned-thermo.inp> <output-root>`.

## Supplemental atomic masses from ASTRA.4/pc

`src/astra_atomic_masses.inc` adds 26 elements present in the local ASTRA.BAS
directory but absent from the pinned NASA subset. Existing masses retain their
original values. The decimals round to the original binary32 values before
conversion to double. These are source-specific reference masses in g/mol,
including the values for Pm, Th and Pu.

The matching tables in the following local files contain 94 little-endian
binary32 values in atomic number order, beginning at the listed byte offsets
(zero-based). The executable files and database are excluded from both archives.

| File | Offset | SHA-256 |
|---|---:|---|
| ASTRA.EXE | 123072 | `bc6a501e20487d72f817b84d6a1d224730fa7292a303a626a557a311647dd00c` |
| INFO.EXE | 71170 | `29a5af6d1441cfbf57a58175410c684e7ff1e95dbf2a5212f4a282c6bf58116c` |

The catalog test checks all 26 values against the source bit patterns and
the atomic amounts printed in 26 two-temperature DOSBox jobs. See
[catalog validation](../docs/research/dos-astra-thermo.md) for the calculation conditions.

# Gas-phase transport data

`transport-trans.inp` is the unmodified byte-for-byte NASA CEA `data/trans.inp`
from commit `2f79a647e85737742fb08a127da00d1ea1d069da`:
https://raw.githubusercontent.com/nasa/cea/2f79a647e85737742fb08a127da00d1ea1d069da/data/trans.inp

SHA-256: `379c514a7f7638371d8d9254a1d653cd078084a9371061aa0b45c5a5c3334d41`.
The upstream NASA CEA distribution includes `LICENSE-NASA.txt` (Apache 2.0) and
`NOTICE-NASA.txt`; cited publications have their own rights and their inclusion
in a record does not establish a separate license for those publications.

`python data/transport-extract.py` checks the original bytes against this hash
before generating `transport-subset.inp` and `../src/transport_data.inc` offline.
The subset preserves the original selected headers and fixed-width rows. The
record header contains the original reference; each V, C and binary V record
retains its own temperature intervals in K. Source polynomial values are
micropoise for V and microwatt/(cm K) for C, and use
`exp(A ln(T) + B/T + C/T^2 + D)`. Use only the interval applicable to the
record, without extrapolation. Presence of an individual or pair record is
not a claim of accuracy for dense fluids, plasma, liquids or solids. Absent
pairs are absent data, not zeros. HNO3 has no record in this pinned transport
file. H2, O2, H2O, H, O, OH, CO, CO2, CH4, N2, N, NO, NO2, NH3, N2O,
N2O4 and C2H5OH each have individual V and C records; the selected subset
contains all 25 pair records among those species. Actual boundaries and
references are in each preserved row and in the embedded dataset.

Molar masses (g/mol) in the generated dataset are transcribed from the NASA
thermo-subset metadata described above (same NASA CEA revision), not derived
from the transport fits. For instance H2=2.01588 and O2=31.9988 g/mol.
No external source is needed for routine generation or compilation. To check
reproduction without replacing files, use `python data/transport-extract.py
--output-root <empty-directory>` and compare the two generated files.

Method references: NASA RP-1311, section 5,
https://ntrs.nasa.gov/citations/19950013764 and NASA TM-4647,
https://ntrs.nasa.gov/citations/19950021761. The file records identify the
underlying publications; their original conditions and uncertainties should
be consulted before interpreting them as experimental validation.
