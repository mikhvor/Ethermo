"""Optional: py -3.12 tests/nasa_alkali_ho_cantera.py <ethermo.exe>.

Compares actual DOS equilibrium against Cantera VCS using the same NASA9 data;
this is not an experimental validation or a model of condensed solutions.
"""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import cantera as ct
import nasa_alkali_cantera as base

exe = Path(sys.argv[1]).resolve()
for temperature in (1000, 2000, 3000):
    for symbol in ("Na", "K"):
        argon = 20 if temperature == 1000 else 0
        inventory = {symbol: 1, "O": 1, "H": 1}
        if argon:
            inventory["Ar"] = argon
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "job.txt"
            composition = ",".join(f"[{element}]={amount}" for element, amount in inventory.items())
            path.write_text(f"<Noion>P=.1,T={temperature},{composition};", encoding="utf-8")
            process = subprocess.run([str(exe), "--dos-file", str(path)], capture_output=True, encoding="utf-8", check=True)
        result = json.loads(process.stdout)
        point = result["points"][0]
        names = point["candidates"]
        specs, phases, _ = base.load_species(names)
        assert {f"{symbol}OH", f"{symbol}OH(L)"}.issubset(names)
        gas_names = [name for name in names if phases[name] == "gas"]
        liquid_names = [name for name in names if phases[name] == "condensed"]
        gas = ct.Solution(name="gas", thermo="ideal-gas", species=[specs[name] for name in gas_names])
        gas.TPX = temperature, 100000, inventory
        mixture_phases = [(gas, sum(inventory.values()))]
        for name in liquid_names:
            phase = ct.Solution(name=name, thermo="fixed-stoichiometry", species=[specs[name]])
            phase.TP = temperature, 100000
            mixture_phases.append((phase, 0))
        mix = ct.Mixture(mixture_phases)
        mix.T, mix.P = temperature, 100000
        mix.equilibrate("TP", solver="vcs", rtol=1e-12, max_steps=30000)
        reference = dict(zip(mix.species_names, map(float, mix.species_moles)))
        for element, quantity in inventory.items():
            assert abs(sum(reference[n] * specs[n].composition.get(element, 0) for n in names) - quantity) < 1e-8 * quantity
        scale = result["input"]["element_moles"][symbol]
        for element, quantity in inventory.items():
            assert abs(result["input"]["element_moles"][element] / scale - quantity) < 1e-12 * quantity
        actual = {item["name"]: item["amount_mol"] / scale for item in point["result"]["species"]}
        for element, quantity in inventory.items():
            assert abs(sum(actual[n] * specs[n].composition.get(element, 0) for n in names) - quantity) < 1e-8 * quantity
        error = max(abs(actual[n] - reference[n]) for n in names)
        assert error < 1e-7, (temperature, symbol, error)
        if argon:
            active = [f"{symbol}OH(L)"] + (["Na2O(c)"] if symbol == "Na" else [])
            for name in active:
                assert name in liquid_names and reference[name] > 1e-5 and actual[name] > 1e-5
                assert abs(actual[name] - reference[name]) < 1e-7
        print(f"{temperature} K {symbol}/O/H normalized maximum difference: {error:.3g}")
