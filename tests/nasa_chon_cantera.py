"""Optional: py -3.12 tests/nasa_chon_cantera.py <ethermo.exe>.

Cantera VCS and Ethermo use identical pinned NASA9 coefficients. This compares
algorithms; it is not an experiment or validation of the underlying data.
"""
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import cantera as ct

exe = str(Path(sys.argv[1]).resolve())
extra = ("C2H", "CH3O", "HCCO", "HNCO", "HNC", "NCO", "CH3CN")
catalog = json.loads(subprocess.run([exe, "--catalog"], capture_output=True, encoding="utf-8", check=True).stdout)
neutral = [s["id"] for s in catalog["species"] if s["phase"] == "gas" and s["charge"] == 0
           and all(k in ("C", "H", "N", "O") or not value for k, value in s["atoms"].items())
           and any(a <= 1000 <= b for a, b in s["intervals_K"])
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


def reference(names, temperature):
    species = load_species(names)
    gas = ct.Solution(name="gas", thermo="ideal-gas", species=species)
    gas.TPX = temperature, 1e5, {"CH4": 1, "O2": 2, "N2": 1}
    gas.equilibrate("TP", solver="vcs", rtol=1e-12, max_steps=10000)
    mean_c = sum(gas.X[gas.species_index(s.name)] * s.composition.get("C", 0) for s in species)
    moles = 1 / mean_c
    amounts = {name: float(gas[name].X[0] * moles) for name in names}
    enthalpy = float(gas.enthalpy_mole * moles / 1000)
    volume = float(moles * (ct.gas_constant / 1000) * temperature / 1e5)
    return gas, amounts, enthalpy, volume


gas, expected, enthalpy, volume = reference(neutral, 2500)
internal = enthalpy - 1e5 * volume
reference_x = gas.X.copy()
cantera_mass = (gas.molecular_weights[gas.species_index("CH4")] + 2 * gas.molecular_weights[gas.species_index("O2")]
                + gas.molecular_weights[gas.species_index("N2")]) / 1000
graphite = load_species(["C(gr)"])[0].thermo
mu = gas.chemical_potentials
affinity = (graphite.h(2500) - 2500 * graphite.s(2500) + mu[gas.species_index("O2")]
            - mu[gas.species_index("CO2")]) / (ct.gas_constant * 2500)
assert affinity >= -1e-8, affinity
for mode in ("HP", "UV"):
    gas.TPX = 2400, 1e5, reference_x
    if mode == "HP":
        gas.HP = enthalpy / cantera_mass, 1e5
    else:
        gas.UV = internal / cantera_mass, volume / cantera_mass
    gas.equilibrate(mode, solver="vcs", rtol=1e-12, max_steps=10000)
    assert abs(gas.T - 2500) < .02, (mode, gas.T)
base = ["--element", "C=1", "--element", "H=4", "--element", "N=2", "--element", "O=4"]
tp = json.loads(subprocess.run([exe, "--temperature", "2500", "--pressure-pa", "100000", *base],
                               capture_output=True, encoding="utf-8", check=True).stdout)
hp = json.loads(subprocess.run([exe, "--pressure-pa", "100000", "--enthalpy-j", repr(enthalpy),
                               "--t-min", "1000", "--t-max", "4000", *base],
                               capture_output=True, encoding="utf-8", check=True).stdout)
mass = (12.0107 + 4 * 1.00794 + 2 * 14.0067 + 4 * 15.9994) / 1000
with tempfile.TemporaryDirectory(prefix="ethermo-chon-") as temp:
    path = Path(temp) / "job.txt"
    path.write_text(f"<Noion>V={volume / mass:.17g},U={internal / (1000 * mass):.17g},[C]=1,[H]=4,[N]=2,[O]=4;", encoding="utf-8")
    uv_job = json.loads(subprocess.run([exe, "--dos-file", str(path), "--t-min", "1000", "--t-max", "4000"],
                                       capture_output=True, encoding="utf-8", check=True).stdout)
    path.write_text("<Ion>P=.1,T=4000,[C]=1,[H]=4,[N]=2,[O]=4;", encoding="utf-8")
    ion_job = json.loads(subprocess.run([exe, "--dos-file", str(path)], capture_output=True, encoding="utf-8", check=True).stdout)

for label, result, basis in (("TP", tp, 1), ("HP", hp["tp_result"], 1), ("UV", uv_job["points"][0]["result"]["tv_result"], mass)):
    actual = {s["name"]: s["amount_mol"] * basis for s in result["species"]}
    assert abs(result["temperature_K"] - 2500) < .02 and abs(result["pressure_Pa"] - 1e5) < 1
    for name in extra:
        assert abs(actual[name] / expected[name] - 1) < 1e-5, (label, name, actual[name], expected[name])
    assert max(abs(actual[name] - expected[name]) for name in neutral) < 1e-6
    assert actual["C(gr)"] == 0
    assert result["max_kkt_residual"] < 1e-8
    print(label, "T=", result["temperature_K"], "HNC=", actual["HNC"])

point = ion_job["points"][0]
gas_ids = {s["id"] for s in catalog["species"] if s["phase"] == "gas"}
ion_gas, ion_expected, _, _ = reference([name for name in point["candidates"] if name in gas_ids], 4000)
ion_actual = {s["name"]: s["amount_mol"] * mass for s in point["result"]["species"]}
for name in (*extra, "e-", "NO+"):
    assert abs(ion_actual[name] / ion_expected[name] - 1) < 1e-5, (name, ion_actual[name], ion_expected[name])
assert abs(point["result"]["charge_residual_mol"]) < 1e-8 and point["result"]["max_kkt_residual"] < 1e-8
assert ion_actual["C(gr)"] == 0
mu = ion_gas.chemical_potentials
affinity = (graphite.h(4000) - 4000 * graphite.s(4000) + mu[ion_gas.species_index("O2")]
            - mu[ion_gas.species_index("CO2")]) / (ct.gas_constant * 4000)
assert affinity >= -1e-8, affinity
print("ion TP T=4000 HNC=", ion_actual["HNC"], "e-=", ion_actual["e-"])
