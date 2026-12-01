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
