"""Independent TP comparison on shared NASA9 data, not ASTRA validation.

Usage: py -3.12 tests/nasa_example_gases_cantera.py <ethermo.exe>
"""
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import cantera as ct

exe = str(Path(sys.argv[1]).resolve())
lines = Path("data/thermo-subset.inp").read_text(encoding="utf-8").splitlines()
records = {}
i = 0
while i < len(lines):
    name, meta = lines[i][:18].strip(), lines[i + 1]
    count = int(meta[:2])
    records[name] = (lines[i:i + 2 + 3 * count], meta, count)
    i += 2 + 3 * count

for name, atoms, source in (("C2O", {"C": 2., "O": 1.}, "Gurvich"),):
    rows, meta, count = records[name]
    actual = {meta[k:k+2].strip(): float(meta[k+2:k+8]) for k in range(10, 50, 8)
              if meta[k:k+2].strip()}
    assert actual == atoms and meta[51:52] == "0" and count == 2, name
    assert source.lower() in rows[0].lower(), (name, rows[0])
    assert [(float(rows[2+3*k][:11]), float(rows[2+3*k][11:22])) for k in range(count)] == [(300.,1000.),(1000.,6000.)]

def load(names):
    result = []
    for name in names:
        rows, meta, count = records[name]
        atoms = {meta[k:k+2].strip().capitalize(): float(meta[k+2:k+8])
                 for k in range(10, 50, 8) if meta[k:k+2].strip()}
        coeff = [count]
        for k in range(count):
            row = rows[2+3*k]
            values = re.findall(r"[+-]?\d\.\d+D[+-]\d+", rows[3+3*k] + rows[4+3*k])
            coeff.extend([float(row[:11]), float(row[11:22])] +
                         [float(v.replace("D", "E")) for v in values[:7] + values[-2:]])
        species = ct.Species(name, atoms)
        species.thermo = ct.Nasa9PolyMultiTempRegion(coeff[1], coeff[-10], 100000, coeff)
        result.append(species)
    return result

for names, initial, elements, basis in (
    (["C", "C2", "C3", "O", "O2", "CO", "CO2", "C2O"],
     {"CO": 2, "O2": 1}, {"C": 2., "O": 4.}, "C"),
):
    species = load(names)
    gas = ct.Solution(name="gas", thermo="ideal-gas", species=species)
    gas.TPX = 2500, 100000, initial
    gas.equilibrate("TP", solver="vcs", rtol=1e-12, max_steps=10000)
    average = sum(gas.X[gas.species_index(s.name)] * s.composition.get(basis, 0) for s in species)
    total = elements[basis] / average
    expected = {name: float(gas[name].X[0] * total) for name in names}
    command = [exe, "--temperature", "2500", "--pressure-pa", "100000",
               "--candidates", ",".join(names)]
    for element, amount in elements.items():
        command.extend(["--element", f"{element}={amount}"])
    run = subprocess.run(command, capture_output=True, encoding="utf-8", check=True, timeout=60)
    doc = json.loads(run.stdout)
    actual = {entry["name"]: entry["amount_mol"] for entry in doc["species"]}
    assert set(actual) == set(names)
    assert max(abs(actual[n] - expected[n]) for n in names) < 1e-6, (actual, expected)
    assert doc["max_kkt_residual"] < 1e-8
    for element, amount in elements.items():
        residual = sum(actual[s.name] * s.composition.get(element, 0) for s in species) - amount
        assert abs(residual) < 1e-7, (element, residual)
    print("TP NASA9/Cantera agrees:", ",".join(names))

outside = subprocess.run([exe, "--temperature", "6001", "--pressure-pa", "100000",
                          "--element", "C=2", "--element", "O=1", "--candidates", "C2O"],
                         capture_output=True, encoding="utf-8", timeout=60)
assert outside.returncode == 2 and "outside data interval for C2O" in outside.stderr
print("C2O outside its NASA interval is rejected")

# The DOS interface, without --candidates, must discover the added species.
with tempfile.TemporaryDirectory(prefix="ethermo-example-auto-") as temp:
    path = Path(temp) / "job.txt"
    for source, expected, excluded in (
        ("<Noion>P=.1,T=2500,[C]=2,[O]=4;", {"C2O"}, set()),
        ("<Noion>P=.1,T=2500,[C]=2,[O]=4,DEL=C2O;", {"CO"}, {"C2O"}),
    ):
        path.write_text(source, encoding="utf-8")
        run = subprocess.run([exe, "--dos-file", str(path)], capture_output=True,
                             encoding="utf-8", check=True, timeout=60)
        doc = json.loads(run.stdout)
        assert doc["status"] == "complete", doc
        selected = set(doc["points"][0]["candidates"])
        assert expected <= selected and not (excluded & selected), (source, selected)
print("DOS automatic candidate selection and DEL passed")
