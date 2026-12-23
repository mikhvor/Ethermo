"""Optional: py -3.12 tests/dos_mx_cantera.py <ethermo.exe>.

Directly checks DOS MX JSON against Cantera/SciPy on the same NASA9 data.
It checks numerical consistency, not experimental accuracy or nonideal MX.
"""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import cantera as ct
import numpy as np
from scipy.optimize import root

if len(sys.argv) != 2:
    raise SystemExit("Usage: py -3.12 tests/dos_mx_cantera.py <ethermo.exe>")
import nasa_alkali_cantera as nasa

exe = Path(sys.argv[1]).resolve()
names = ["K", "Na", "K2", "Na2", "KNa", "K(L)", "Na(L)"]
species, phases, _ = nasa.load_species(names)
assert all(phases[n] == "gas" for n in names[:5])
assert all(phases[n] == "condensed" for n in names[5:])
for name in names[5:]:
    record = dict(species[name].input_data)
    record["equation-of-state"] = {"model": "constant-volume", "molar-density": "1.0e9 kmol/m^3"}
    species[name] = ct.Species.from_dict(record)

atoms = np.array([[1, 0, 2, 0, 1, 1, 0], [0, 1, 0, 2, 1, 0, 1]], dtype=float)
T = 1300.0
R = ct.gas_constant / 1000  # J/(mol K)

def equations(amounts, pressure):
    ng, nl = amounts[:5].sum(), amounts[5:].sum()
    g = np.array([(species[n].thermo.h(T) - T * species[n].thermo.s(T)) / (ct.gas_constant * T) for n in names])
    gas_mu = g[:5] + np.log(amounts[:5] / ng) + np.log(pressure / 100000)
    # Ethermo neglects condensed volume; use the same zero-volume model.
    liquid_mu = g[5:] + np.log(amounts[5:] / nl)
    return np.r_[atoms @ amounts - 1, gas_mu[2] - 2*gas_mu[0],
                 gas_mu[3] - 2*gas_mu[1], gas_mu[4] - gas_mu[0] - gas_mu[1],
                 gas_mu[0] - liquid_mu[0], gas_mu[1] - liquid_mu[1]]

def properties(amounts, pressure):
    h0 = np.array([species[n].thermo.h(T)/1000 for n in names])
    s0 = np.array([species[n].thermo.s(T)/1000 for n in names])
    cp0 = np.array([species[n].thermo.cp(T)/1000 for n in names])
    h = amounts @ h0
    s = amounts @ s0
    for group, correction in ((amounts[:5], np.log(pressure/100000)), (amounts[5:], 0)):
        total = group.sum()
        if total:
            positive = group[group > 0]
            s -= R * np.sum(positive * (np.log(positive/total) + correction))
    return {"enthalpy_J": h, "entropy_J_per_K": s,
            "gibbs_energy_J": h-T*s, "frozen_heat_capacity_J_per_K": amounts @ cp0}

for pressure in (450000.0, 1000000.0):
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp)/"mx.txt"
        path.write_text(f"<Noion>P={pressure/1e6},T=1300,[K]=1,[Na]=1,MX1=k*K,k*Na;", encoding="utf-8")
        proc = subprocess.run([str(exe), "--dos-file", str(path)], capture_output=True, encoding="utf-8", check=True)
    document = json.loads(proc.stdout)
    point = document["points"][0]
    result = point["result"]
    assert document["status"] == "complete" and point["status"] == "ok"
    assert result["model"] == "ideal-gas-ideal-solution"
    assert any("идеальн" in warning for warning in document["warnings"])
    assert any("смешиваемость" in warning for warning in document["warnings"])
    basis = document["input"]["element_moles"]["K"]
    assert basis > 0 and abs(document["input"]["element_moles"]["Na"]/basis-1) < 1e-12
    actual = {entry["name"]: entry for entry in result["species"]}
    assert set(actual) == set(names)
    for name in names:
        assert actual[name]["phase"] == phases[name]
        assert actual[name].get("solution_group") == ("MX1" if name in names[5:] else None)
    amounts = np.array([actual[name]["amount_mol"]/basis for name in names])
    assert np.all(np.isfinite(amounts)) and np.all(amounts >= 0)
    assert np.max(np.abs(atoms @ amounts-1)) < 1e-9

    gas = ct.Solution(name="gas", thermo="ideal-gas", species=[species[n] for n in names[:5]])
    liquid = ct.Solution(name="solution", thermo="ideal-condensed", species=[species[n] for n in names[5:]])
    gas.TPX = T, pressure, {"K": .5, "Na": .5}
    liquid.TPX = T, pressure, {"K(L)": .5, "Na(L)": .5}
    mix = ct.Mixture([(gas, 1), (liquid, 1)])
    mix.T, mix.P = T, pressure
    mix.equilibrate("TP", solver="vcs", rtol=1e-12, max_steps=10000)
    reference = np.array(mix.species_moles)
    assert np.max(np.abs(atoms @ reference-1)) < 1e-8
    if pressure == 450000:
        assert np.all(reference > 0) and np.all(amounts > 0)
        refined = root(lambda z: equations(np.exp(z), pressure), np.log(reference), tol=1e-12)
        reference = np.exp(refined.x)
        assert np.max(np.abs(equations(reference, pressure))) < 1e-12
        assert np.max(np.abs(equations(amounts, pressure))) < 1e-9
    else:
        assert np.all(amounts[:5] == 0) and np.all(amounts[5:] > 0)
        assert result["properties"]["ideal_gas_volume_m3"] == 0
        assert any("объём конденсата неизвестен" in warning for warning in document["warnings"])
    error = np.max(np.abs(amounts-reference))
    assert error < 1e-8, (pressure, amounts, reference)
    expected_props = properties(reference, pressure)
    for key, expected in expected_props.items():
        got = result["properties"][key]/basis
        assert abs(got-expected) < 1e-7*max(1, abs(expected)), (pressure, key, got, expected)
    print(f"DOS MX {pressure/1e6:g} MPa: amounts max error {error:.3g}; H/S/G/Cp and balances agree")


def check_oxide_solution(ion, alpha, pressure):
    # The binary solution can evaporate while a separate sodium oxide
    # phase remains. Allow VCS to choose both phases independently.
    feed = {"K": 1., "Na": 1., "O": alpha, "Ar": alpha / 2}
    scale = 1 / (.0390983 + .02298977 + .0159994 * alpha + .039948 * alpha / 2)
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp) / "fuel.inp"
        path.write_text(f"<{ion}>P={pressure},T=1000,1050,1080,1100,1150,1200,1300,1400,"
                        f"FUEL=(K1Na),OX=(O2Ar),ALPHA={alpha},MX1=k*Na,k*K;", encoding="ascii")
        proc = subprocess.run([str(exe), "--dos-file", str(path)], capture_output=True, check=True)
    points = json.loads(proc.stdout)["points"]
    assert len(points) == 8
    for point in points:
        assert point["status"] == "ok"
        result = point["result"]
        t = result["temperature_K"]
        ids = point["candidates"]
        specs, kinds, _ = nasa.load_species(ids)
        gases = [n for n in ids if kinds[n] == "gas"]
        solids = [n for n in ids if kinds[n] == "condensed"]
        liquids = ["K(L)", "Na(L)"]
        # Apply the same negligible-volume limit to every condensate,
        # including the oxides outside the solution.
        for n in solids:
            record = dict(specs[n].input_data)
            record["equation-of-state"] = {"model": "constant-volume", "molar-density": "1.0e9 kmol/m^3"}
            specs[n] = ct.Species.from_dict(record)
        vapor = ct.Solution(name="gas", thermo="ideal-gas", species=[specs[n] for n in gases])
        solution = ct.Solution(name="solution", thermo="ideal-condensed", species=[specs[n] for n in liquids])
        vapor.TPX = t, pressure * 1e6, feed
        solution.TPX = t, pressure * 1e6, {"K(L)": .5, "Na(L)": .5}
        initial = [(vapor, sum(feed.values())), (solution, 0)]
        for n in solids:
            if n not in liquids:
                oxide = ct.Solution(name=n, thermo="fixed-stoichiometry", species=[specs[n]])
                oxide.TP = t, pressure * 1e6
                initial.append((oxide, 0))
        system = ct.Mixture(initial)
        system.T, system.P = t, pressure * 1e6
        system.equilibrate("TP", solver="vcs", rtol=1e-12, max_steps=10000)
        expected = dict(zip(system.species_names, system.species_moles * scale))
        actual = {a["name"]: a["amount_mol"] for a in result["species"]}
        assert set(actual) == set(expected)
        worst = max((abs(actual[n] - expected[n]), n) for n in ids)
        assert worst[0] < 2e-6, (ion, alpha, pressure, t, worst)


for mode in ("Noion", "Ion"):
    for ratio in (.1, .2):
        for p_mpa in (.1, .2):
            check_oxide_solution(mode, ratio, p_mpa)
print("DOS MX FUEL/OX: 64 states with separate oxides agree with Cantera")
