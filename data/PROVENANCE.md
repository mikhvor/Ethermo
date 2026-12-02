# Thermodynamic data

`thermo-subset.inp` contains unmodified records from NASA CEA `data/thermo.inp`,
commit `2f79a647e85737742fb08a127da00d1ea1d069da`:
https://github.com/nasa/cea/blob/2f79a647e85737742fb08a127da00d1ea1d069da/data/thermo.inp

SHA-256 of the full upstream file: `fa7746572952d74e249e818a82a35c113829742fb421a308e167185528884363`.

The associated NASA CEA NOTICE and Apache 2.0 license are included here. Each
record names its original source. Temperature intervals are in kelvin; the
polynomials yield Cp/R, H/(RT), S/R; R is in J/(mol K). Standard pressure is
100000 Pa. Only the listed NASA gas records and graphite are used; a molecular
formula supplied by a user does not imply thermodynamic properties of a fuel.
`extract_nasa.py` regenerates the embedded table from the pinned upstream file.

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
