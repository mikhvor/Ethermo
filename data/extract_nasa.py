"""Extract the pinned NASA CEA NASA9 entries into the embedded C++ table.

Usage: python data/extract_nasa.py <path-to-pinned-thermo.inp>
"""
import json
import hashlib
import re
import sys
from pathlib import Path

source = Path(sys.argv[1]).read_bytes()
expected = "fa7746572952d74e249e818a82a35c113829742fb421a308e167185528884363"
if hashlib.sha256(source).hexdigest() != expected:
    raise ValueError("Input does not match the pinned NASA thermo.inp SHA-256")
lines = source.decode("utf-8").splitlines()
names = ["O2", "H2", "H2O", "H", "O", "OH", "CO", "CO2", "CH4",
         "N2", "N", "NO", "NO2", "NH3", "N2O", "HNO3", "N2O4",
         "C2H5OH", "C(gr)"]
selected = []
objects = []
for name in names:
    hits = [i for i, line in enumerate(lines) if line[:18].strip() == name]
    if len(hits) != 1:
        raise ValueError(f"{name}: expected one entry, found {len(hits)}")
    i = hits[0]
    header, metadata = lines[i:i + 2]
    count = int(metadata[:2])
    if count <= 0:
        raise ValueError(f"{name}: no temperature intervals")
    atoms = {a: float(v) for a, v in
             re.findall(r"([A-Z][a-z]?)\s+([0-9]+\.[0-9]+)", metadata)
             if a in ("C", "H", "O", "N")}
    if not atoms:
        raise ValueError(f"{name}: no elemental composition")
    record = lines[i:i + 2 + count * 3]
    selected.extend(record)
    intervals = []
    for j in range(count):
        row = record[2 + j * 3]
        low, high = float(row[:11]), float(row[11:22])
        coeff = re.findall(r"[+-]?\d\.\d+D[+-]\d+",
                           record[3 + j * 3] + record[4 + j * 3])
        if len(coeff) not in (9, 10):
            raise ValueError(f"{name}, interval {j}: {len(coeff)} coefficients")
        # Some NASA records explicitly print the unused eighth coefficient.
        coeff = coeff[:7] + coeff[-2:]
        intervals.append("{" + str(low) + "," + str(high) + ",{"
                         + ",".join(v.replace("D", "E") for v in coeff) + "}}")
    elements = ",".join(str(atoms.get(e, 0)) for e in "CHON")
    objects.append("{" + json.dumps(name) + ", {" + elements + "}, "
                   + ("true" if name == "C(gr)" else "false") + ", {"
                   + ",".join(intervals) + "}, false, 0.0, "
                   + json.dumps(header[18:].strip()) + "}")
Path("data/thermo-subset.inp").write_text("\n".join(selected) + "\n", encoding="utf-8")
Path("src/nasa_data.inc").write_text(
    "// Generated from data/thermo-subset.inp; NASA CEA revision "
    "2f79a647e85737742fb08a127da00d1ea1d069da.\n"
    + ",\n".join(objects) + "\n", encoding="utf-8")
print(f"Extracted {len(objects)} species")
