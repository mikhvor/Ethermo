"""Optional: py -3.12 tests/nasa_nho_cantera.py <ethermo.exe> (Cantera 3.2).

VCS and Ethermo use identical pinned NASA9 records; this is a comparison of
algorithms, not an independent experiment or validation of the source data.
"""
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import cantera as ct

exe = str(Path(sys.argv[1]).resolve())
extra = ("HNO", "HNO2", "N2H2", "NO3", "N2O3", "N2O5")
catalog = json.loads(subprocess.run([exe, "--catalog"], capture_output=True, encoding="utf-8", check=True).stdout)
neutral = [s["id"] for s in catalog["species"] if s["phase"] == "gas" and s["charge"] == 0
           and all(k in ("H", "N", "O") or not value for k, value in s["atoms"].items())
           and any(a <= 300 <= b for a, b in s["intervals_K"])
           and any(a <= 4000 <= b for a, b in s["intervals_K"])]
assert all(name in neutral for name in extra)
lines = Path("data/thermo-subset.inp").read_text(encoding="utf-8").splitlines()


def load_species(names):
    output = []
    i = 0
    while i < len(lines):
        name, metadata = lines[i][:18].strip(), lines[i + 1]
        count = int(metadata[:2])
        if name in names:
            atoms = {}
            for offset in range(10, 50, 8):
                element, value = metadata[offset:offset + 2].strip(), float(metadata[offset + 2:offset + 8])
                if element and value:
                    atoms[element.capitalize()] = value
            coeff = [count]
            for k in range(count):
                row = lines[i + 2 + 3 * k]
                values = re.findall(r"[+-]?\d\.\d+D[+-]\d+", lines[i + 3 + 3 * k] + lines[i + 4 + 3 * k])
                coeff.extend([float(row[:11]), float(row[11:22])] +
                             [float(v.replace("D", "E")) for v in values[:7] + values[-2:]])
            item = ct.Species(name, atoms, charge=-atoms.get("E", 0))
            item.thermo = ct.Nasa9PolyMultiTempRegion(coeff[1], coeff[-10], 100000, coeff)
            output.append(item)
        i += 2 + 3 * count
    assert {s.name for s in output} == set(names)
    return output


def equilibrium(names):
    species = load_species(names)
    gas = ct.Solution(name="gas", thermo="ideal-gas", species=species)
    gas.TPX = 2500, 100000, {"N2H4": 1, "N2O4": 1}  # H=N=O=4 mol.
    gas.equilibrate("TP", solver="vcs", rtol=1e-12, max_steps=10000)
    mean_h = sum(gas.X[gas.species_index(s.name)] * s.composition.get("H", 0) for s in species)
    moles = 4 / mean_h
    amounts = {name: float(gas[name].X[0] * moles) for name in names}
    enthalpy = float(gas.enthalpy_mole * moles / 1000)
    volume = float(moles * (ct.gas_constant / 1000) * 2500 / 100000)
    mass = (gas.molecular_weights[gas.species_index("N2H4")] + gas.molecular_weights[gas.species_index("N2O4")]) / 1000
    return gas, amounts, enthalpy, volume, mass


gas, expected, enthalpy, volume, cantera_mass = equilibrium(neutral)
internal = enthalpy - 100000 * volume
old_x = gas.X.copy()
for mode in ("HP", "UV"):
    # Seed with a nearby state; the two solvers still perform independent HP/UV equilibrium.
    gas.TPX = 2400, 100000, old_x
    if mode == "HP":
        gas.HP = enthalpy / cantera_mass, 100000
    else:
        gas.UV = internal / cantera_mass, volume / cantera_mass
    gas.equilibrate(mode, solver="vcs", rtol=1e-12, max_steps=10000)
    assert abs(gas.T - 2500) < .01, (mode, gas.T)

base = ["--element", "H=4", "--element", "N=4", "--element", "O=4"]
tp = json.loads(subprocess.run([exe, "--temperature", "2500", "--pressure-pa", "100000", *base],
                               capture_output=True, encoding="utf-8", check=True).stdout)
hp = json.loads(subprocess.run([exe, "--pressure-pa", "100000", "--enthalpy-j", repr(enthalpy),
                               "--t-min", "300", "--t-max", "4000", *base],
                               capture_output=True, encoding="utf-8", check=True).stdout)
ethermo_mass = (4 * 1.00794 + 4 * 14.0067 + 4 * 15.9994) / 1000
with tempfile.TemporaryDirectory(prefix="ethermo-nho-") as temp:
    path = Path(temp) / "job.txt"
    path.write_text(f"<Noion>V={volume / ethermo_mass:.17g},U={internal / (1000 * ethermo_mass):.17g},[H]=4,[N]=4,[O]=4;", encoding="utf-8")
    uv_job = json.loads(subprocess.run([exe, "--dos-file", str(path), "--t-min", "300", "--t-max", "4000"],
                                       capture_output=True, encoding="utf-8", check=True).stdout)
    path.write_text("<Ion>P=.1,T=2500,[H]=4,[N]=4,[O]=4;", encoding="utf-8")
    ion_job = json.loads(subprocess.run([exe, "--dos-file", str(path)],
                                        capture_output=True, encoding="utf-8", check=True).stdout)
uv = uv_job["points"][0]["result"]["tv_result"]
for label, result, basis in (("TP", tp, 1.0), ("HP", hp["tp_result"], 1.0), ("UV", uv, ethermo_mass)):
    actual = {s["name"]: s["amount_mol"] * basis for s in result["species"]}
    assert abs(result["temperature_K"] - 2500) < .02, (label, result["temperature_K"])
    assert abs(result["pressure_Pa"] - 100000) < 1, (label, result["pressure_Pa"])
    assert max(abs(actual[n] - expected[n]) for n in neutral) < 1e-6, label
    for name in extra:
        assert abs(actual[name] / expected[name] - 1) < 1e-5, (label, name, actual[name], expected[name])
    assert result["max_kkt_residual"] < 1e-8, label
    print(label, "T=", result["temperature_K"], "P=", result["pressure_Pa"], "HNO=", actual["HNO"])

point = ion_job["points"][0]
ion_gas, ion_expected, _, _, _ = equilibrium(point["candidates"])
ion = point["result"]
ion_actual = {s["name"]: s["amount_mol"] * ethermo_mass for s in ion["species"]}
for name in (*extra, "e-", "H3O+", "NO+"):
    assert abs(ion_actual[name] / ion_expected[name] - 1) < 1e-5, (name, ion_actual[name], ion_expected[name])
assert max(abs(ion_actual[n] - ion_expected[n]) for n in point["candidates"]) < 1e-6
assert abs(ion["charge_residual_mol"]) < 1e-8 and ion["max_kkt_residual"] < 1e-8
print("ion TP T=", ion["temperature_K"], "HNO=", ion_actual["HNO"], "e-=", ion_actual["e-"])
