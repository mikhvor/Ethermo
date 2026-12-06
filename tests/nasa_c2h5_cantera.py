"""Optional independent check: py -3.12 tests/nasa_c2h5_cantera.py <ethermo.exe>.

Cantera 3.2 VCS and Ethermo use the same pinned NASA9 coefficients. This
compares algorithms and is not an experimental validation of the data.
"""
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import cantera as ct

exe = str(Path(sys.argv[1]).resolve())
names = ["H2", "H", "CH4", "C", "C2", "C3", "CH", "CH2", "CH3",
         "C2H4", "C2H6", "C2H5", "C4", "C5"]
lines = Path("data/thermo-subset.inp").read_text(encoding="utf-8").splitlines()
species = []
i = 0
while i < len(lines):
    name, metadata = lines[i][:18].strip(), lines[i + 1]
    count = int(metadata[:2])
    if name in names:
        atoms = {}
        for offset in range(10, 50, 8):
            element = metadata[offset:offset + 2].strip()
            value = float(metadata[offset + 2:offset + 8])
            if element and value:
                atoms[element.capitalize()] = value
        coeff = [count]
        for k in range(count):
            row = lines[i + 2 + 3 * k]
            values = re.findall(r"[+-]?\d\.\d+D[+-]\d+", lines[i + 3 + 3 * k] + lines[i + 4 + 3 * k])
            coeff.extend([float(row[:11]), float(row[11:22])] +
                         [float(v.replace("D", "E")) for v in values[:7] + values[-2:]])
        item = ct.Species(name, atoms)
        item.thermo = ct.Nasa9PolyMultiTempRegion(coeff[1], coeff[-10], 100000, coeff)
        species.append(item)
    i += 2 + 3 * count
assert {s.name for s in species} == set(names)

gas = ct.Solution(name="gas", thermo="ideal-gas", species=species)
gas.TPX = 2000, 1e7, {"CH4": 1, "C2H4": 1}  # 3 mol C, 8 mol H.
gas.equilibrate("TP", solver="vcs", rtol=1e-12, max_steps=10000)
mean_c = sum(gas.X[gas.species_index(s.name)] * s.composition.get("C", 0) for s in species)
gas_mol = 3 / mean_c
expected = {name: float(gas[name].X[0] * gas_mol) for name in names}
enthalpy = float(gas.enthalpy_mole * gas_mol / 1000)
volume = float(gas_mol * (ct.gas_constant / 1000) * 2000 / 1e7)
internal = enthalpy - 1e7 * volume
# Cantera's atomic weights differ slightly from the pinned Ethermo values.
cantera_mass = (gas.molecular_weights[gas.species_index("CH4")] +
                gas.molecular_weights[gas.species_index("C2H4")]) / 1000
ethermo_mass = (3 * 12.0107 + 8 * 1.00794) / 1000
for mode in ("HP", "UV"):
    gas.TPX = 2100, 1e7, {"CH4": 1, "C2H4": 1}
    if mode == "HP":
        gas.HP = enthalpy / cantera_mass, 1e7
    else:
        gas.UV = internal / cantera_mass, volume / cantera_mass
    gas.equilibrate(mode, solver="vcs", rtol=1e-12, max_steps=10000)
    assert abs(gas.T - 2000) < .01, (mode, gas.T)

candidate_option = ",".join(names)
base = ["--element", "C=3", "--element", "H=8", "--candidates", candidate_option]
tp = json.loads(subprocess.run([exe, "--temperature", "2000", "--pressure-pa", "10000000", *base],
                               capture_output=True, encoding="utf-8", check=True).stdout)
hp = json.loads(subprocess.run([exe, "--pressure-pa", "10000000", "--enthalpy-j", repr(enthalpy),
                               "--t-min", "1800", "--t-max", "2200", *base],
                               capture_output=True, encoding="utf-8", check=True).stdout)
with tempfile.TemporaryDirectory(prefix="ethermo-c2h5-") as temp:
    path = Path(temp) / "uv.txt"
    path.write_text(f"<Noion>V={volume / ethermo_mass:.17g},U={internal / (1000 * ethermo_mass):.17g},[C]=3,[H]=8;", encoding="utf-8")
    job = json.loads(subprocess.run([exe, "--dos-file", str(path), "--candidates", candidate_option,
                                    "--t-min", "1800", "--t-max", "2200"],
                                    capture_output=True, encoding="utf-8", check=True).stdout)
uv = job["points"][0]["result"]["tv_result"]
for label, result, basis in (("TP", tp, 1.0), ("HP", hp["tp_result"], 1.0), ("UV", uv, ethermo_mass)):
    actual = {s["name"]: s["amount_mol"] * basis for s in result["species"]}
    assert abs(result["temperature_K"] - 2000) < .01, (label, result["temperature_K"])
    assert abs(result["pressure_Pa"] - 1e7) < 10, (label, result["pressure_Pa"])
    assert abs(actual["C2H5"] / expected["C2H5"] - 1) < 1e-5, (label, actual["C2H5"], expected["C2H5"])
    assert max(abs(actual[n] - expected[n]) for n in names) < 1e-6, label
    assert result["max_kkt_residual"] < 1e-8, label
    print(label, "T=", result["temperature_K"], "P=", result["pressure_Pa"], "C2H5=", actual["C2H5"])
